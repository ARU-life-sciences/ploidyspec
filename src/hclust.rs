//! scipy.cluster.hierarchy as ploidyspec uses it, ported line for line from
//! scipy 1.16.2's _hierarchy.pyx so that ties break the same way:
//! `fcluster(linkage(y, method="average"), t, criterion="maxclust")`.
//! linkage(average) is nn_chain, then a stable sort of the merges by distance
//! and union-find relabelling; maxclust is a binary search over each node's
//! maximum merge distance, then the monocrit depth-first labelling.

/// condensed_index(n, i, j) for i != j
fn ci(n: usize, i: usize, j: usize) -> usize {
    let (i, j) = if i < j { (i, j) } else { (j, i) };
    n * i - (i * (i + 1)) / 2 + (j - i - 1)
}

/// linkage(y, method="average") for a condensed distance vector y (float64).
/// Rows [x, y, dist, size] with scipy's labels.
pub fn linkage_average(y: &[f64], n: usize) -> Vec<[f64; 4]> {
    assert_eq!(y.len(), n * (n.saturating_sub(1)) / 2);
    let mut z = vec![[0.0f64; 4]; n.saturating_sub(1)];
    let mut d = y.to_vec();
    let mut size = vec![1usize; n];
    let mut chain = vec![0usize; n];
    let mut chain_len = 0usize;
    for k in 0..n.saturating_sub(1) {
        if chain_len == 0 {
            chain_len = 1;
            chain[0] = (0..n).find(|&i| size[i] > 0).unwrap();
        }
        let (mut x, mut yy, mut current_min);
        yy = 0;
        loop {
            x = chain[chain_len - 1];
            if chain_len > 1 {
                yy = chain[chain_len - 2];
                current_min = d[ci(n, x, yy)];
            } else {
                current_min = f64::INFINITY;
            }
            for i in 0..n {
                if size[i] == 0 || x == i {
                    continue;
                }
                let dist = d[ci(n, x, i)];
                if dist < current_min {
                    current_min = dist;
                    yy = i;
                }
            }
            if chain_len > 1 && yy == chain[chain_len - 2] {
                break;
            }
            chain[chain_len] = yy;
            chain_len += 1;
        }
        chain_len -= 2;
        let (x, y2) = if x > yy { (yy, x) } else { (x, yy) };
        let (nx, ny) = (size[x], size[y2]);
        z[k] = [x as f64, y2 as f64, current_min, (nx + ny) as f64];
        size[x] = 0;
        size[y2] = nx + ny;
        for i in 0..n {
            let ni = size[i];
            if ni == 0 || i == y2 {
                continue;
            }
            // _average: (size_x * d_xi + size_y * d_yi) / (size_x + size_y)
            let (dxi, dyi) = (d[ci(n, i, x)], d[ci(n, i, y2)]);
            d[ci(n, i, y2)] = (nx as f64 * dxi + ny as f64 * dyi) / (nx + ny) as f64;
        }
    }
    // np.argsort(Z[:, 2], kind="mergesort"): stable
    let mut order: Vec<usize> = (0..z.len()).collect();
    order.sort_by(|&a, &b| z[a][2].partial_cmp(&z[b][2]).unwrap());
    let mut z: Vec<[f64; 4]> = order.into_iter().map(|i| z[i]).collect();
    label(&mut z, n);
    z
}

/// LinkageUnionFind relabelling of a sorted dendrogram.
fn label(z: &mut [[f64; 4]], n: usize) {
    let mut parent: Vec<usize> = (0..2 * n - 1).collect();
    let mut size = vec![1usize; 2 * n - 1];
    let mut next = n;
    let find = |parent: &mut Vec<usize>, x0: usize| -> usize {
        let mut x = x0;
        while parent[x] != x {
            x = parent[x];
        }
        let mut p = x0;
        while parent[p] != x {
            let np = parent[p];
            parent[p] = x;
            p = np;
        }
        x
    };
    for row in z.iter_mut() {
        let (x, y) = (row[0] as usize, row[1] as usize);
        let (xr, yr) = (find(&mut parent, x), find(&mut parent, y));
        if xr < yr {
            row[0] = xr as f64;
            row[1] = yr as f64;
        } else {
            row[0] = yr as f64;
            row[1] = xr as f64;
        }
        parent[xr] = next;
        parent[yr] = next;
        size[next] = size[xr] + size[yr];
        row[3] = size[next] as f64;
        next += 1;
    }
}

fn get_max_dist_for_each_cluster(z: &[[f64; 4]], n: usize) -> Vec<f64> {
    let mut md = vec![0.0f64; n - 1];
    let mut visited = vec![false; 2 * n - 1];
    let mut cur = vec![0usize; n];
    let mut k: isize = 0;
    cur[0] = 2 * n - 2;
    while k >= 0 {
        let root = cur[k as usize] - n;
        let (lc, rc) = (z[root][0] as usize, z[root][1] as usize);
        if lc >= n && !visited[lc] {
            visited[lc] = true;
            k += 1;
            cur[k as usize] = lc;
            continue;
        }
        if rc >= n && !visited[rc] {
            visited[rc] = true;
            k += 1;
            cur[k as usize] = rc;
            continue;
        }
        let mut m = z[root][2];
        if lc >= n && md[lc - n] > m {
            m = md[lc - n];
        }
        if rc >= n && md[rc - n] > m {
            m = md[rc - n];
        }
        md[root] = m;
        k -= 1;
    }
    md
}

fn cluster_monocrit(z: &[[f64; 4]], mc: &[f64], t: &mut [usize], cutoff: f64, n: usize) {
    let (mut n_cluster, mut leader): (usize, isize) = (0, -1);
    let mut visited = vec![false; 2 * n - 1];
    let mut cur = vec![0usize; n];
    let mut k: isize = 0;
    cur[0] = 2 * n - 2;
    while k >= 0 {
        let root = cur[k as usize] - n;
        let (lc, rc) = (z[root][0] as usize, z[root][1] as usize);
        if leader == -1 && mc[root] <= cutoff {
            leader = root as isize;
            n_cluster += 1;
        }
        if lc >= n && !visited[lc] {
            visited[lc] = true;
            k += 1;
            cur[k as usize] = lc;
            continue;
        }
        if rc >= n && !visited[rc] {
            visited[rc] = true;
            k += 1;
            cur[k as usize] = rc;
            continue;
        }
        if lc < n {
            if leader == -1 {
                n_cluster += 1;
            }
            t[lc] = n_cluster;
        }
        if rc < n {
            if leader == -1 {
                n_cluster += 1;
            }
            t[rc] = n_cluster;
        }
        if leader == root as isize {
            leader = -1;
        }
        k -= 1;
    }
}

/// fcluster(Z, max_nc, criterion="maxclust"): labels 1.. per observation.
pub fn fcluster_maxclust(z: &[[f64; 4]], n: usize, max_nc: usize) -> Vec<usize> {
    let mut t = vec![0usize; n];
    if max_nc >= n {
        for (i, x) in t.iter_mut().enumerate() {
            *x = i + 1;
        }
        return t;
    }
    let mc = get_max_dist_for_each_cluster(z, n);
    let (mut lower, mut upper): (isize, isize) = (-1, n as isize - 1);
    let mut cur = vec![0usize; n];
    while upper - lower > 1 {
        let i = ((lower + upper) >> 1) as usize;
        let thresh = mc[i];
        let mut visited = vec![false; 2 * n - 1];
        let mut nc = 0usize;
        let mut k: isize = 0;
        cur[0] = 2 * n - 2;
        'walk: while k >= 0 {
            let root = cur[k as usize] - n;
            let (lc, rc) = (z[root][0] as usize, z[root][1] as usize);
            if mc[root] <= thresh {
                nc += 1;
                if nc > max_nc {
                    break 'walk;
                }
                k -= 1;
                visited[lc] = true;
                visited[rc] = true;
                continue;
            }
            if !visited[lc] {
                visited[lc] = true;
                if lc >= n {
                    k += 1;
                    cur[k as usize] = lc;
                    continue;
                } else {
                    nc += 1;
                    if nc > max_nc {
                        break 'walk;
                    }
                }
            }
            if !visited[rc] {
                visited[rc] = true;
                if rc >= n {
                    k += 1;
                    cur[k as usize] = rc;
                    continue;
                } else {
                    nc += 1;
                    if nc > max_nc {
                        break 'walk;
                    }
                }
            }
            k -= 1;
        }
        if nc > max_nc {
            lower = i as isize;
        } else {
            upper = i as isize;
        }
    }
    cluster_monocrit(z, &mc, &mut t, mc[upper as usize], n);
    t
}

/// The condensed upper triangle of a square matrix (squareform).
pub fn condensed(m: &[Vec<f64>]) -> Vec<f64> {
    let n = m.len();
    let mut out = Vec::with_capacity(n * n.saturating_sub(1) / 2);
    for i in 0..n {
        for j in (i + 1)..n {
            out.push(m[i][j]);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// tests/data/hclust_vectors.tsv: N, condensed distances, max_nc, scipy's labels
    /// (written by make_hclust_vectors.py with scipy 1.16.2), many with ties.
    #[test]
    fn matches_scipy() {
        let text = include_str!("../tests/data/hclust_vectors.tsv");
        let mut n_cases = 0;
        for line in text.lines().filter(|l| !l.starts_with('#')) {
            let p: Vec<&str> = line.split('\t').collect();
            let n: usize = p[0].parse().unwrap();
            let y: Vec<f64> = p[1].split(',').map(|v| v.parse().unwrap()).collect();
            let t: usize = p[2].parse().unwrap();
            let want: Vec<usize> = p[3].split(',').map(|v| v.parse().unwrap()).collect();
            let z = linkage_average(&y, n);
            assert_eq!(fcluster_maxclust(&z, n, t), want, "n={n} t={t} y={y:?}");
            n_cases += 1;
        }
        assert!(n_cases >= 200, "{n_cases}");
    }
}
