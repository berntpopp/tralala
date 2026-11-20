//! Most likely unit chain of a fixed length through a repeat segment's grammar (ws-31): the
//! units a read-less consensus slot takes, so a template ends where the chain may end.

/// Unit indices of the best `n`-unit path from the start weights through the sparse
/// transitions (`floor` elsewhere) to an end state (any unit when none is listed). Ties keep
/// the lower unit index and the first-listed end state. Empty when that path needs an unlisted
/// transition (a 5-unit `MUC1` has no `1 .. 9` chain): the caller keeps its start unit then.
pub(crate) fn grammar_path(
    start_ln: &[f64],
    (trans, floor): (&[Vec<(u16, f64)>], f64),
    end_states: &[u16],
    n: usize,
) -> Vec<usize> {
    let k = start_ln.len();
    if n == 0 || k == 0 {
        return Vec::new();
    }
    let t = |u: usize, v: usize| {
        (trans
            .get(u)
            .and_then(|r| r.iter().find(|e| usize::from(e.0) == v)))
        .map_or(floor, |e| e.1)
    };
    let mut score = start_ln.to_vec();
    let mut back: Vec<Vec<usize>> = Vec::with_capacity(n - 1);
    for _ in 1..n {
        let (next, from): (Vec<f64>, Vec<usize>) = (0..k)
            .map(|v| {
                (0..k).fold((f64::NEG_INFINITY, 0), |best, u| {
                    let s = score[u] + t(u, v);
                    if s > best.0 { (s, u) } else { best }
                })
            })
            .unzip();
        score = next;
        back.push(from);
    }
    let ends: Vec<usize> = if end_states.is_empty() {
        (0..k).collect()
    } else {
        end_states
            .iter()
            .map(|&e| usize::from(e))
            .filter(|&e| e < k)
            .collect()
    };
    let mut last = ends.first().copied().unwrap_or(0);
    for &e in &ends {
        if score[e] > score[last] {
            last = e;
        }
    }
    let mut path = vec![last; n];
    for (i, from) in back.iter().enumerate().rev() {
        path[i] = from[path[i + 1]];
    }
    let listed = |w: &[usize]| {
        trans
            .get(w[0])
            .is_some_and(|r| r.iter().any(|e| usize::from(e.0) == w[1]))
    };
    if path.windows(2).all(listed) {
        path
    } else {
        Vec::new()
    }
}

#[cfg(test)]
mod tests {
    use super::grammar_path;

    /// `(R2)n R3`: `R2` start, `R2 -> R2 | R3` at one half each, `R3` the only end.
    #[test]
    fn walks_to_the_end_state() {
        let h = 0.5_f64.ln();
        let trans = vec![vec![(0, h), (1, h)], vec![]];
        let path = grammar_path(&[0.0, -20.0], (&trans, -20.0), &[1], 4);
        assert_eq!(path, vec![0, 0, 0, 1]);
        assert_eq!(
            grammar_path(&[0.0, -20.0], (&trans, -20.0), &[], 3),
            vec![0, 0, 0]
        );
    }
}
