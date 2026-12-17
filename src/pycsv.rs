//! Python's `csv` module, tab-delimited, as ploidyspec's Python version uses it:
//! `csv.writer(f, delimiter="\t")` / `csv.DictWriter(..., delimiter="\t")` write
//! QUOTE_MINIMAL fields joined by tabs and end every row with `\r\n` (the module's
//! default line terminator); `csv.DictReader(f, delimiter="\t")` reads them back.
//! Outputs must match the Python version byte for byte (dev/golden/).

/// One field as csv.writer writes it with QUOTE_MINIMAL: quoted when it holds the
/// delimiter, the quote character or a line break, with quotes doubled.
fn field_d(s: &str, delim: char) -> String {
    if s.contains([delim, '"', '\r', '\n']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// One row, terminated by `\r\n`. A row of a single empty field is written as
/// `""` (csv.writer does so to keep the row from reading back as nothing).
pub fn row<S: AsRef<str>>(fields: &[S]) -> String {
    row_d(fields, '\t')
}

/// A row with another delimiter (csv.writer's default is a comma).
pub fn row_d<S: AsRef<str>>(fields: &[S], delim: char) -> String {
    if fields.len() == 1 && fields[0].as_ref().is_empty() {
        return "\"\"\r\n".to_string();
    }
    let mut out = fields.iter().map(|f| field_d(f.as_ref(), delim)).collect::<Vec<_>>().join(&delim.to_string());
    out.push_str("\r\n");
    out
}

/// Rows of a tab-delimited file as csv.reader parses them (quoted fields may hold
/// tabs, doubled quotes and line breaks; `\r\n` or `\n` ends a row).
pub fn parse(text: &str) -> Vec<Vec<String>> {
    let mut rows = Vec::new();
    let mut row = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut field_started = false;
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            if c == '"' {
                if chars.peek() == Some(&'"') {
                    cur.push('"');
                    chars.next();
                } else {
                    in_quotes = false;
                }
            } else {
                cur.push(c);
            }
            continue;
        }
        match c {
            '"' if !field_started => {
                in_quotes = true;
                field_started = true;
            }
            '\t' => {
                row.push(std::mem::take(&mut cur));
                field_started = false;
            }
            '\r' | '\n' => {
                if c == '\r' && chars.peek() == Some(&'\n') {
                    chars.next();
                }
                if field_started || !cur.is_empty() || !row.is_empty() {
                    row.push(std::mem::take(&mut cur));
                    rows.push(std::mem::take(&mut row));
                }
                field_started = false;
            }
            _ => {
                cur.push(c);
                field_started = true;
            }
        }
    }
    if field_started || !cur.is_empty() || !row.is_empty() {
        row.push(cur);
        rows.push(row);
    }
    rows
}

/// csv.DictReader: the first row names the columns; each later row is a map from
/// column to value (missing trailing fields are absent).
pub fn dict_rows(text: &str) -> Vec<std::collections::HashMap<String, String>> {
    let mut rows = parse(text).into_iter();
    let Some(header) = rows.next() else { return Vec::new() };
    rows.map(|r| header.iter().cloned().zip(r).collect()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quotes_only_when_python_would() {
        assert_eq!(field_d("plain text", '\t'), "plain text");
        assert_eq!(field_d("a\tb", '\t'), "\"a\tb\"");
        assert_eq!(field_d("say \"hi\"", '\t'), "\"say \"\"hi\"\"\"");
        assert_eq!(field_d("line\nbreak", '\t'), "\"line\nbreak\"");
        assert_eq!(field_d("", '\t'), "");
    }

    #[test]
    fn rows_end_crlf_and_round_trip() {
        let r = row(&["HAP1_chr01", "chromosome: 1, \"x\"", "", "12"]);
        assert_eq!(r, "HAP1_chr01\t\"chromosome: 1, \"\"x\"\"\"\t\t12\r\n");
        assert_eq!(row(&[""]), "\"\"\r\n");
        let text = format!("{}{}", row(&["a", "b"]), r);
        let parsed = parse(&text);
        assert_eq!(parsed[1], vec!["HAP1_chr01", "chromosome: 1, \"x\"", "", "12"]);
        let d = dict_rows(&text);
        assert_eq!(d[0]["a"], "HAP1_chr01");
    }
}
