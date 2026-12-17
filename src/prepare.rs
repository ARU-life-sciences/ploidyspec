//! `prepare`: sequences.tsv (one row per chromosome-scale unit) and unplaced.tsv
//! from a manifest of haplotype assemblies. A port of ploidyspec/manifest.py;
//! outputs must equal the Python version's byte for byte (dev/golden/).

use std::collections::{HashMap, HashSet};
use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use fancy_regex::Regex;

use crate::log;
use crate::pycsv;

pub const DEFAULT_CHROM_REGEXES: [&str; 5] = [
    r"chromosome:?\s*(\d+)\b",
    // subgenome-lettered chromosomes: number then letter (wheat 1A-7D) or letter
    // then number (Brassica napus A01/C09)
    r"chromosome:?\s*(\d{1,2})([A-I])\b",
    r"chromosome:?\s*([A-I])(\d{1,2})\b",
    // chromosome-then-haplotype names (SUPER_4_HAP2); the bare pattern below
    // excludes them with (?!_)
    r"SUPER[_-](\d+)_HAP\d+\b",
    r"SUPER[_-](\d+)\b(?!_)",
];
pub const DEFAULT_HAP_REGEX: &str = r"HAP(\d+)[_-]SUPER";
/// Reference haplotype numbered 1..n by length, others from AUTO_OFFSET (replaced by
/// k-mer matching in the matrix stage).
pub const AUTO_OFFSET: i64 = 1001;
const AUTO_MIN_FRAC: f64 = 0.1;
const CONTIG_LEVEL_FACTOR: f64 = 2.0;
/// 1A -> 101, 3B -> 203, C09 -> 309.
const LETTER_BASE: i64 = 100;
const ROADMAP_17: &str = "not yet handled by ploidyspec (ROADMAP 1.7)";

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Naming {
    Detect,
    Names,
    Auto,
}

impl std::str::FromStr for Naming {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s {
            "detect" => Ok(Naming::Detect),
            "names" => Ok(Naming::Names),
            "auto" => Ok(Naming::Auto),
            _ => Err(format!("invalid choice: {s:?} (choose from 'detect', 'names', 'auto')")),
        }
    }
}

/// A chromosome-scale sequence with a haplotype (sequences.tsv row once numbered).
#[derive(Clone, Debug)]
struct Unit {
    hap: String,
    seq_id: String,
    length: u64,
    source: String,
    desc: String,
    chrom: i64,
    numbering: &'static str,
}

impl Unit {
    fn unit_id(&self) -> String {
        format!("{}_chr{:02}", self.hap, self.chrom)
    }
}

type Unplaced = (String, String, u64, &'static str);

/// Python's re.search(pat, s, re.IGNORECASE).
fn icase(pat: &str) -> Result<Regex> {
    Regex::new(&format!("(?i){pat}")).with_context(|| format!("bad regex {pat:?}"))
}

fn is_unlocalised(re: &Regex, seq_id: &str, desc: &str) -> bool {
    re.is_match(seq_id).unwrap_or(false) || re.is_match(desc).unwrap_or(false)
}

/// The groups that took part in a match, in group order (Python: m.groups()
/// without the Nones).
fn matched_groups(re: &Regex, s: &str) -> Result<Option<Vec<String>>> {
    Ok(re.captures(s)?.map(|c| {
        (1..c.len()).filter_map(|i| c.get(i).map(|m| m.as_str().to_string())).collect()
    }))
}

/// Chromosome number from a header; a pattern with a letter group as well as a
/// number group (1A, A01) gives LETTER_BASE * letter + number.
fn match_chrom(desc: &str, regexes: &[Regex]) -> Result<Option<i64>> {
    for re in regexes {
        if let Some(groups) = matched_groups(re, desc)? {
            let num = groups
                .iter()
                .find(|g| !g.is_empty() && g.chars().all(|c| c.is_ascii_digit()))
                .with_context(|| format!("chromosome pattern {:?} matched {desc:?} without a number group", re.as_str()))?;
            let mut n: i64 = num.parse()?;
            if let Some(letter) = groups.iter().find(|g| !g.is_empty() && g.chars().all(char::is_alphabetic)) {
                let mut cs = letter.chars();
                let (Some(c), None) = (cs.next(), cs.next()) else {
                    bail!("chromosome pattern {:?}: letter group {letter:?} is not one letter", re.as_str());
                };
                let up = c.to_uppercase().next().unwrap();
                n += LETTER_BASE * (up as i64 - 'A' as i64 + 1);
            }
            return Ok(Some(n));
        }
    }
    Ok(None)
}

fn match_hap(desc: &str, re: &Regex) -> Result<Option<String>> {
    match matched_groups(re, desc)? {
        None => Ok(None),
        Some(g) => match g.into_iter().next() {
            Some(first) => Ok(Some(format!("HAP{first}"))),
            None => bail!("haplotype pattern {:?} has no group that matched {desc:?}", re.as_str()),
        },
    }
}

/// [(fasta, hap_label)]; relative paths against the manifest's own directory.
fn read_manifest(path: &Path) -> Result<Vec<(String, String)>> {
    let text = fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?;
    let base = absolute(path)?.parent().map(Path::to_path_buf).unwrap_or_default();
    let mut rows = Vec::new();
    for raw in text.split_inclusive('\n') {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if parts.len() < 2 {
            bail!("manifest line malformed (need <fasta>\\t<hap_label|AUTO>): {line:?}");
        }
        let fasta = expand_user(parts[0]);
        let fasta = if Path::new(&fasta).is_absolute() {
            fasta
        } else {
            join(&base, &fasta)
        };
        rows.push((fasta, parts[1].to_string()));
    }
    Ok(rows)
}

/// os.path.abspath: cwd-joined and normalised, without resolving symlinks.
pub fn absolute(p: &Path) -> Result<PathBuf> {
    let joined = if p.is_absolute() { p.to_path_buf() } else { std::env::current_dir()?.join(p) };
    let mut out = PathBuf::new();
    for c in joined.components() {
        match c {
            std::path::Component::ParentDir => {
                out.pop();
            }
            std::path::Component::CurDir => {}
            other => out.push(other.as_os_str()),
        }
    }
    Ok(out)
}

/// os.path.join(base, rel) as a string (no normalisation, as Python).
fn join(base: &Path, rel: &str) -> String {
    let b = base.to_string_lossy();
    if b.ends_with('/') || b.is_empty() {
        format!("{b}{rel}")
    } else {
        format!("{b}/{rel}")
    }
}

fn expand_user(p: &str) -> String {
    if p == "~" || p.starts_with("~/") {
        if let Ok(home) = std::env::var("HOME") {
            return format!("{home}{}", &p[1..]);
        }
    }
    p.to_string()
}

#[derive(PartialEq)]
enum GzipKind {
    Bgzf,
    Gzip,
}

fn gzip_kind(path: &str) -> Result<Option<GzipKind>> {
    let mut head = Vec::with_capacity(18);
    fs::File::open(path)?.take(18).read_to_end(&mut head)?;
    if head.len() < 2 || head[..2] != [0x1f, 0x8b] {
        return Ok(None);
    }
    let bgzf = head.len() >= 14 && head[3] & 4 != 0 && &head[12..14] == b"BC";
    Ok(Some(if bgzf { GzipKind::Bgzf } else { GzipKind::Gzip }))
}

fn basename(p: &str) -> &str {
    p.rsplit('/').next().unwrap_or(p)
}

fn dirname(p: &str) -> &str {
    p.rfind('/').map(|i| &p[..i]).unwrap_or("")
}

/// os.access(dir, os.W_OK)
fn dir_writable(dir: &str) -> bool {
    extern "C" {
        fn access(path: *const std::os::raw::c_char, mode: std::os::raw::c_int) -> std::os::raw::c_int;
    }
    const W_OK: std::os::raw::c_int = 2;
    let d = if dir.is_empty() { "." } else { dir };
    match std::ffi::CString::new(d) {
        Ok(c) => unsafe { access(c.as_ptr(), W_OK) == 0 },
        Err(_) => false,
    }
}

/// The path the Python version records as the source (manifest.usable_fasta).
/// Plain gzip is recompressed as BGZF into <outdir>/inputs/<name> (the Python
/// version's choice when bgzip is available; samtools cannot index plain gzip,
/// and the later stages of the Python version read sources with samtools). A FASTA
/// without its index in a read-only directory is linked from <outdir>/inputs/.
fn usable_fasta(fasta: &str, outdir: &Path, threads: usize) -> Result<String> {
    let kind = gzip_kind(fasta)?;
    let staged = outdir.join("inputs");
    let name = basename(fasta);
    let staged_s = join(outdir, "inputs");
    if kind == Some(GzipKind::Gzip) {
        let out = format!("{staged_s}/{name}");
        if !Path::new(&out).exists() {
            fs::create_dir_all(&staged)?;
            log(&format!("{name} is plain gzip, which samtools cannot index; recompressing with bgzip into {out}"));
            recompress_bgzf(fasta, &format!("{out}.part"), threads)?;
            fs::rename(format!("{out}.part"), &out)?;
        }
        return Ok(out);
    }
    let mut indexes = vec![format!("{fasta}.fai")];
    if kind == Some(GzipKind::Bgzf) {
        indexes.push(format!("{fasta}.gzi"));
    }
    let abs = absolute(Path::new(fasta))?;
    let parent = abs.parent().map(|p| p.to_string_lossy().to_string()).unwrap_or_default();
    if indexes.iter().all(|i| Path::new(i).exists()) || dir_writable(&parent) {
        return Ok(fasta.to_string());
    }
    fs::create_dir_all(&staged)?;
    let link = format!("{staged_s}/{name}");
    if fs::symlink_metadata(&link).is_err() {
        log(&format!("{} is read-only; indexing {name} under {staged_s}", dirname(fasta)));
        std::os::unix::fs::symlink(&abs, &link)?;
    }
    Ok(link)
}

fn recompress_bgzf(src: &str, dst: &str, threads: usize) -> Result<()> {
    let mut r = mmft::open_with_threads(src, threads)?;
    let mut out = mmft::Out::open(dst, threads)?;
    while let Some(rec) = r.next()? {
        out.fasta(rec.head, &rec.bases(), 60)?;
    }
    out.finish()?;
    Ok(())
}

/// One pass over the FASTA: [(name, length)] in file order (as samtools' .fai:
/// the name runs to the first whitespace) and the Python version's description
/// for each name (manifest.read_descriptions: the header split at its first
/// *space*, later headers winning; a name whose split differs gets "").
fn names_lengths_descs(fasta: &str, threads: usize) -> Result<(Vec<(String, u64)>, HashMap<String, String>)> {
    let mut r = mmft::open_with_threads(fasta, threads).with_context(|| format!("reading {fasta}"))?;
    let mut order = Vec::new();
    let mut seen = HashSet::new();
    let mut descs = HashMap::new();
    while let Some(rec) = r.next()? {
        let head = std::str::from_utf8(rec.head).with_context(|| format!("{fasta}: header is not UTF-8"))?;
        let name_end = head.find(|c: char| c.is_ascii_whitespace()).unwrap_or(head.len());
        let name = head[..name_end].to_string();
        if !seen.insert(name.clone()) {
            bail!("{fasta}: duplicate sequence name {name:?} (samtools faidx refuses it)");
        }
        let (key, desc) = head.split_once(' ').unwrap_or((head, ""));
        descs.insert(key.to_string(), desc.to_string());
        order.push((name, rec.seq_len() as u64));
    }
    Ok((order, descs))
}

/// Ids long enough to be chromosomes: >= min_frac x the median length of the
/// longer half (lengths already >= min_len).
fn chromosome_scale(lengths: &[(String, u64)], min_frac: f64) -> HashSet<String> {
    if lengths.is_empty() {
        return HashSet::new();
    }
    let mut ordered: Vec<u64> = lengths.iter().map(|(_, n)| *n).collect();
    ordered.sort_unstable_by(|a, b| b.cmp(a));
    let top = &ordered[..std::cmp::max(1, (ordered.len() + 1) / 2)];
    let cutoff = min_frac * top[top.len() / 2] as f64;
    lengths.iter().filter(|(_, n)| *n as f64 >= cutoff).map(|(s, _)| s.clone()).collect()
}

/// {(source, seq_id): (chrom, hap)} from an earlier auto-numbered sequences.tsv.
fn previous_auto_numbers(outdir: &Path) -> Result<HashMap<(String, String), (i64, String)>> {
    let path = outdir.join("sequences.tsv");
    if !path.exists() {
        return Ok(HashMap::new());
    }
    let text = fs::read_to_string(&path)?;
    let mut out = HashMap::new();
    for r in pycsv::dict_rows(&text) {
        if r.get("numbering").map(String::as_str) == Some("auto") {
            out.insert((r["source"].clone(), r["seq_id"].clone()), (r["chrom"].parse()?, r["hap"].clone()));
        }
    }
    Ok(out)
}

/// Group key: (source, hap), in first-seen order.
fn ordered_groups(units: &[Unit]) -> Vec<((String, String), Vec<Unit>)> {
    let mut groups: Vec<((String, String), Vec<Unit>)> = Vec::new();
    for u in units {
        let key = (u.source.clone(), u.hap.clone());
        match groups.iter_mut().find(|(k, _)| *k == key) {
            Some((_, v)) => v.push(u.clone()),
            None => groups.push((key, vec![u.clone()])),
        }
    }
    groups
}

/// Number chromosome-scale sequences without names (manifest.auto_number).
fn auto_number(candidates: &[Unit], outdir: &Path) -> Result<(Vec<Unit>, Vec<Unplaced>)> {
    let groups = ordered_groups(candidates);
    let mut excluded = Vec::new();
    let mut kept: Vec<Vec<Unit>> = Vec::new();
    for (_, seqs) in &groups {
        let lens: Vec<(String, u64)> = seqs.iter().map(|s| (s.seq_id.clone(), s.length)).collect();
        let ok = chromosome_scale(&lens, AUTO_MIN_FRAC);
        let mut k: Vec<Unit> = seqs.iter().filter(|s| ok.contains(&s.seq_id)).cloned().collect();
        k.sort_by(|a, b| b.length.cmp(&a.length)); // stable, as Python's sorted
        kept.push(k);
        excluded.extend(
            seqs.iter()
                .filter(|s| !ok.contains(&s.seq_id))
                .map(|s| (s.seq_id.clone(), s.source.clone(), s.length, "auto-not-chromosome-scale")),
        );
    }
    if groups.is_empty() {
        return Ok((Vec::new(), excluded));
    }
    let contig_level = |i: usize| {
        let mut others: Vec<usize> = (0..groups.len()).filter(|&o| o != i).map(|o| kept[o].len()).collect();
        others.sort_unstable();
        !others.is_empty() && kept[i].len() as f64 > CONTIG_LEVEL_FACTOR * others[others.len() / 2] as f64
    };
    let mut eligible: Vec<usize> = (0..groups.len()).filter(|&i| !contig_level(i)).collect();
    if eligible.is_empty() {
        eligible = (0..groups.len()).collect();
    }
    // max by (n kept, -manifest order): the first group among the largest
    let refi = *eligible
        .iter()
        .max_by(|&&a, &&b| kept[a].len().cmp(&kept[b].len()).then(b.cmp(&a)))
        .unwrap();
    let previous = previous_auto_numbers(outdir)?;
    let reuse = kept.iter().flatten().all(|s| previous.contains_key(&(s.source.clone(), s.seq_id.clone())));
    let mut rows = Vec::new();
    for (gi, k) in kept.iter().enumerate() {
        for (rank, s) in k.iter().enumerate() {
            let mut u = s.clone();
            if reuse {
                let (chrom, hap) = &previous[&(s.source.clone(), s.seq_id.clone())];
                u.chrom = *chrom;
                u.hap = hap.clone();
            } else {
                u.chrom = if gi == refi { rank as i64 + 1 } else { AUTO_OFFSET + rank as i64 };
            }
            u.numbering = "auto";
            rows.push(u);
        }
    }
    log(&format!(
        "auto chromosome numbering: reference {} ({} chromosome-scale sequences, numbered by length); other \
         haplotypes numbered by k-mer matching in the matrix stage{}",
        groups[refi].0 .1,
        kept[refi].len(),
        if reuse { " (reusing the numbering of the existing sequences.tsv)" } else { "" }
    ));
    Ok((rows, excluded))
}

fn contig_level_notes(rows: &[Unit]) -> Vec<String> {
    let mut counts: Vec<((String, String), usize)> = Vec::new();
    for r in rows {
        let key = (r.source.clone(), r.hap.clone());
        match counts.iter_mut().find(|(k, _)| *k == key) {
            Some((_, n)) => *n += 1,
            None => counts.push((key, 1)),
        }
    }
    let mut notes = Vec::new();
    if counts.len() < 2 {
        return notes;
    }
    for (key, n) in &counts {
        let mut others: Vec<usize> = counts.iter().filter(|(k, _)| k != key).map(|(_, v)| *v).collect();
        others.sort_unstable();
        let typical = others[others.len() / 2];
        if typical > 0 && *n as f64 > CONTIG_LEVEL_FACTOR * typical as f64 {
            notes.push(format!(
                "{} ({}) has {n} chromosome-scale sequences against {typical} in the other haplotypes: it looks \
                 contig-level. Contig-level haplotypes are {ROADMAP_17}; place its contigs on a scaffolded \
                 haplotype of the same individual first with workflows/prep/scaffold_by_reference.py.",
                key.1,
                basename(&key.0)
            ));
        }
    }
    notes
}

pub struct Options<'a> {
    pub manifest: &'a Path,
    pub outdir: &'a Path,
    pub min_len: u64,
    pub chrom_regexes: Vec<String>,
    pub hap_regex: Option<String>,
    pub naming: Naming,
    pub threads: usize,
}

pub fn prepare(o: &Options) -> Result<PathBuf> {
    let chrom_res: Vec<Regex> = if o.chrom_regexes.is_empty() {
        DEFAULT_CHROM_REGEXES.iter().map(|p| icase(p)).collect::<Result<_>>()?
    } else {
        o.chrom_regexes.iter().map(|p| icase(p)).collect::<Result<_>>()?
    };
    let hap_re = icase(o.hap_regex.as_deref().unwrap_or(DEFAULT_HAP_REGEX))?;
    let unloc = icase(r"unloc|unlocali[sz]ed|_random\b")?;

    let mut rows: Vec<Unit> = Vec::new();
    let mut unplaced: Vec<Unplaced> = Vec::new();
    let mut candidates: Vec<Unit> = Vec::new();
    let mut notes: Vec<String> = Vec::new();
    for (fasta, hap_label) in read_manifest(o.manifest)? {
        if !Path::new(&fasta).exists() {
            bail!("manifest references missing file: {fasta}");
        }
        let fasta = usable_fasta(&fasta, o.outdir, o.threads)?;
        let (lengths, descs) = names_lengths_descs(&fasta, o.threads)?;
        let n_before = candidates.len();
        let auto_hap = hap_label.to_uppercase() == "AUTO";
        for (seq_id, length) in &lengths {
            let desc = descs.get(seq_id).cloned().unwrap_or_default();
            if *length < o.min_len {
                unplaced.push((seq_id.clone(), fasta.clone(), *length, "below-min-len"));
                continue;
            }
            let hap = if auto_hap {
                // curated assemblies use bare headers (">SUPER_1"): fall back to the id
                match match_hap(&desc, &hap_re)?.or(match_hap(seq_id, &hap_re)?) {
                    Some(h) => h,
                    None => {
                        unplaced.push((seq_id.clone(), fasta.clone(), *length, "no-hap-match"));
                        continue;
                    }
                }
            } else {
                hap_label.clone()
            };
            if is_unlocalised(&unloc, seq_id, &desc) {
                unplaced.push((seq_id.clone(), fasta.clone(), *length, "unlocalised"));
                continue;
            }
            let unit = Unit {
                hap,
                seq_id: seq_id.clone(),
                length: *length,
                source: fasta.clone(),
                desc,
                chrom: 0,
                numbering: "names",
            };
            candidates.push(unit.clone());
            let chrom = if o.naming == Naming::Auto {
                None
            } else {
                match match_chrom(&unit.desc, &chrom_res)? {
                    Some(c) if c != 0 => Some(c),
                    _ => match_chrom(seq_id, &chrom_res)?, // Python: `a or b`, so 0 falls through
                }
            };
            match chrom {
                None => unplaced.push((seq_id.clone(), fasta.clone(), *length, "no-chrom-match")),
                Some(c) => rows.push(Unit { chrom: c, ..unit }),
            }
        }
        if auto_hap && candidates.len() == n_before && lengths.iter().any(|(_, n)| *n >= o.min_len) {
            notes.push(format!(
                "{} is labelled AUTO but no header matched the haplotype pattern (--hap-regex), so none of its \
                 sequences were used. Separating several haplotypes inside one file without names is {ROADMAP_17}: \
                 split the file by haplotype and label each in the manifest, or pass --hap-regex.",
                basename(&fasta)
            ));
        }
    }

    let named: HashSet<(String, String)> = rows.iter().map(|r| (r.source.clone(), r.hap.clone())).collect();
    let cand_keys: HashSet<(String, String)> = candidates.iter().map(|c| (c.source.clone(), c.hap.clone())).collect();
    let unnamed: HashSet<&(String, String)> = cand_keys.difference(&named).collect();
    if o.naming == Naming::Auto
        || (o.naming == Naming::Detect && !candidates.is_empty() && (rows.is_empty() || !unnamed.is_empty()))
    {
        if o.naming == Naming::Detect && rows.is_empty() {
            log("no sequence header matched a chromosome-number pattern -- numbering chromosomes automatically \
                 (--chrom-naming auto)");
        } else if o.naming == Naming::Detect {
            let mut haps: Vec<&str> = unnamed.iter().map(|(_, h)| h.as_str()).collect();
            haps.sort_unstable();
            log(&format!(
                "{} has no sequence with a chromosome number while the other haplotypes do -- numbering all \
                 chromosomes automatically (--chrom-naming auto); pass --chrom-naming names to keep the names",
                haps.join(", ")
            ));
        }
        let (auto_rows, excluded) = auto_number(&candidates, o.outdir)?;
        rows = auto_rows;
        unplaced.retain(|u| u.3 != "no-chrom-match");
        unplaced.extend(excluded);
    }

    notes.extend(contig_level_notes(&rows));
    let named: HashSet<(String, String)> = rows.iter().map(|r| (r.source.clone(), r.hap.clone())).collect();
    if !rows.is_empty() && rows.iter().any(|r| r.numbering == "names") {
        for key in cand_keys.difference(&named) {
            notes.push(format!(
                "{} ({}) has no sequence with a chromosome number while the other haplotypes do. If its headers \
                 simply use another naming scheme, pass --chrom-regex or --chrom-naming auto. If it is \
                 contig-level, that is {ROADMAP_17}: place its contigs on a scaffolded haplotype first with \
                 workflows/prep/scaffold_by_reference.py.",
                key.1,
                basename(&key.0)
            ));
        }
    }
    for note in &notes {
        log(&format!("NOTE: {note}"));
    }

    let mut seen: HashMap<String, String> = HashMap::new();
    for r in &rows {
        let id = r.unit_id();
        if let Some(prev) = seen.get(&id) {
            if *prev != r.seq_id {
                bail!(
                    "duplicate unit_id {id:?}: both {prev:?} and {:?} map to it -- refine --chrom-regex/--hap-regex",
                    r.seq_id
                );
            }
        }
        seen.insert(id, r.seq_id.clone());
    }

    rows.sort_by(|a, b| a.hap.cmp(&b.hap).then(a.chrom.cmp(&b.chrom))); // stable
    fs::create_dir_all(o.outdir)?;
    let seq_tsv = o.outdir.join("sequences.tsv");
    let mut text = pycsv::row(&["unit_id", "hap", "chrom", "seq_id", "length", "source", "desc", "numbering"]);
    for r in &rows {
        text.push_str(&pycsv::row(&[
            r.unit_id(),
            r.hap.clone(),
            r.chrom.to_string(),
            r.seq_id.clone(),
            r.length.to_string(),
            r.source.clone(),
            r.desc.clone(),
            r.numbering.to_string(),
        ]));
    }
    fs::write(&seq_tsv, text)?;
    let unplaced_path = join(o.outdir, "unplaced.tsv");
    if !unplaced.is_empty() {
        let mut text = pycsv::row(&["seq_id", "source", "length", "reason"]);
        for (s, src, n, why) in &unplaced {
            text.push_str(&pycsv::row(&[s.clone(), src.clone(), n.to_string(), why.to_string()]));
        }
        fs::write(&unplaced_path, text)?;
    }
    let mut haps: Vec<&str> = rows.iter().map(|r| r.hap.as_str()).collect();
    haps.sort_unstable();
    haps.dedup();
    let mut chroms: Vec<i64> = rows.iter().map(|r| r.chrom).collect();
    chroms.sort_unstable();
    chroms.dedup();
    log(&format!(
        "prepared {} chromosome-scale units ({} haplotypes: {}; {} chromosome numbers); {} sequences excluded -> {}",
        rows.len(),
        haps.len(),
        haps.join(", "),
        chroms.len(),
        unplaced.len(),
        unplaced_path
    ));
    Ok(seq_tsv)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn defaults() -> Vec<Regex> {
        DEFAULT_CHROM_REGEXES.iter().map(|p| icase(p).unwrap()).collect()
    }

    #[test]
    fn chromosome_numbers_from_headers() {
        let re = defaults();
        let cases = [
            ("Taxon genome assembly, chromosome: 12", Some(12)),
            ("chromosome 1A", Some(101)),
            ("chromosome: C09", Some(309)),
            ("SUPER_4_HAP2", Some(4)),
            ("SUPER_7", Some(7)),
            ("SUPER_7_unloc_1", None), // (?!_) leaves the unlocalised piece out
            ("scaffold_12", None),
        ];
        for (desc, want) in cases {
            assert_eq!(match_chrom(desc, &re).unwrap(), want, "{desc}");
        }
    }

    #[test]
    fn haplotype_from_header() {
        let re = icase(DEFAULT_HAP_REGEX).unwrap();
        assert_eq!(match_hap("hap2_super_3", &re).unwrap(), Some("HAP2".to_string()));
        assert_eq!(match_hap("SUPER_3", &re).unwrap(), None);
    }

    #[test]
    fn chromosome_scale_cutoff() {
        let l = |v: &[(&str, u64)]| v.iter().map(|(s, n)| (s.to_string(), *n)).collect::<Vec<_>>();
        // longer half [100, 90]; median of it (index 1) = 90; cutoff 9
        let got = chromosome_scale(&l(&[("a", 100), ("b", 90), ("c", 9), ("d", 8)]), 0.1);
        assert_eq!(got, ["a", "b", "c"].iter().map(|s| s.to_string()).collect());
    }
}
