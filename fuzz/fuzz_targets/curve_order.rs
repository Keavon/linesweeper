#![no_main]

use arbitrary::Unstructured;
use kurbo::CubicBez;
use libfuzzer_sys::fuzz_target;
use linesweeper::curve::intersect_cubics;

fn monotonic_beziers(u: &mut Unstructured<'_>) -> Result<(CubicBez, CubicBez), arbitrary::Error> {
    let c0 = linesweeper::arbitrary::monotonic_bezier(u)?;
    let c1 = linesweeper::arbitrary::another_monotonic_bezier(u, &c0)?;
    Ok((c0, c1))
}

fuzz_target!(|data: &[u8]| {
    let mut u = Unstructured::new(data);
    if let Ok((c0, c1)) = monotonic_beziers(&mut u) {
        // Filter out purely-horizontal curves, and curves
        // with non-overlapping y-ranges.
        if c0.p0.y != c0.p3.y && c1.p0.y != c1.p3.y && c0.p0.y.max(c1.p0.y) < c0.p3.y.min(c1.p3.y) {
            // We don't actually assert any ordering properties on c0 and c1. That's because the
            // process of dividing c0 and c1 into almost-horizontal and not-almost horizontal segments
            // can introduce some small errors that are difficult to account for. On the other hand,
            // we don't actually care about accounting for them: the reason we care about correct ordering
            // for intersecting cubics is because we need to avoid comparison loops. But comparison loops
            // can only be introduced by mismatched comparisons between different *pairs* of curves:
            // they can't be introduced by a single curve's almost-horizontal-segment decomposition.
            //
            // So in this fuzz test, we don't actually test anything directly. We rely on the debug
            // assertions built into intersect_cubics, which take place after the almost-horizontal-segment
            // decomposition.
            let _ = intersect_cubics(c0, c1, 1e-4, 1e-3);
        }
    }
});
