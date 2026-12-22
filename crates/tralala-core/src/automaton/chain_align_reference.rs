//! The full-table chain distance and guide alignment of v0.6.18, kept as the parity reference.

/// Full-table distance: insertion or deletion `1`, substitution `3`.
pub(in crate::automaton) fn unit_chain_distance(a: &[u16], b: &[u16]) -> u32 {
    let m = b.len();
    let mut prev: Vec<u32> = (0..=u32::try_from(m).unwrap_or(0)).collect();
    let mut cur = vec![0_u32; m + 1];
    for (i, &ua) in a.iter().enumerate() {
        cur[0] = u32::try_from(i + 1).unwrap_or(u32::MAX);
        for (j, &ub) in b.iter().enumerate() {
            let diag = prev[j] + if ua == ub { 0 } else { 3 };
            let up = prev[j + 1] + 1;
            let left = cur[j] + 1;
            cur[j + 1] = diag.min(up).min(left);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[m]
}

/// Full-table alignment of a read's chain to the guide.
pub(in crate::automaton) fn align_chain_to_guide(
    read_chain: &[u16],
    guide: &[u16],
    lone: &[bool],
) -> Vec<Option<usize>> {
    let m = read_chain.len();
    let n = guide.len();
    if m == 0 || n == 0 {
        return vec![None; m];
    }
    let stride = n + 1;
    let mut ops = vec![0_u8; (m + 1) * stride];
    ops[1..=n].fill(2);
    let mut prev: Vec<u32> = (0..=u32::try_from(n).unwrap_or(0)).collect();
    let mut cur = vec![0_u32; stride];
    for (i, &ru) in read_chain.iter().enumerate() {
        ops[(i + 1) * stride] = 1;
        cur[0] = u32::try_from(i + 1).unwrap_or(u32::MAX);
        for (j, &gu) in guide.iter().enumerate() {
            let sub = if lone.get(j) == Some(&true) { 2 } else { 3 };
            let diag = prev[j] + if ru == gu { 0 } else { sub };
            let up = prev[j + 1] + 1;
            let left = cur[j] + 1;
            if diag <= up && diag <= left {
                cur[j + 1] = diag;
                ops[(i + 1) * stride + j + 1] = 0;
            } else if up <= left {
                cur[j + 1] = up;
                ops[(i + 1) * stride + j + 1] = 1;
            } else {
                cur[j + 1] = left;
                ops[(i + 1) * stride + j + 1] = 2;
            }
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    let mut mapping = vec![None; m];
    let (mut i, mut j) = (m, n);
    while i > 0 || j > 0 {
        match ops[i * stride + j] {
            0 => {
                mapping[i - 1] = Some(j - 1);
                i -= 1;
                j -= 1;
            }
            1 => i -= 1,
            _ => j -= 1,
        }
    }
    mapping
}
