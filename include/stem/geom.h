#pragma once

#include "keel/array.h"
#include "keel/core.h"
#include "keel/error.h"
#include "keel/md_ref.h"
#include "keel/memory.h"
#include "keel/ref.h"
#include "keel/result.h"

namespace stem::geom {

using keel::Allocator;
using keel::Array;
using keel::ArrayRef;
using keel::Error;
using keel::f64;
using keel::MatRef;
using keel::MutArrayRef;
using keel::MutByteRef;
using keel::MutMatRef;
using keel::Result;
using keel::u8;
using keel::usize;

// ============================================================================
// 1. 2D Polygons
// ============================================================================

/// Unsigned area of a 2D polygon via the shoelace formula (returns 0 if n < 3,
/// or InvalidArgument if `x.size() != y.size()`).
[[nodiscard]] Result<f64> polyarea(ArrayRef<f64> x, ArrayRef<f64> y) noexcept;

/// Point-in-polygon ray-casting test for a single query point `(xq, yq)`.
/// Returns `ErrorCode::InvalidArgument` if `xv.size() != yv.size()`, `xv.size() < 3`,
/// or any query/vertex coordinate is non-finite.
[[nodiscard]] Result<bool> inpolygon_point(f64 xq, f64 yq, ArrayRef<f64> xv,
                                           ArrayRef<f64> yv) noexcept;

/// Batch point-in-polygon test: writes 1 (inside/on-boundary) or 0 (outside or non-finite query) to `out`.
/// Returns `ErrorCode::InvalidArgument` if `xq.size() != yq.size()`, `xv.size() != yv.size()`,
/// `xv.size() < 3`, `out.size() < xq.size()`, or any polygon vertex is non-finite.
[[nodiscard]] Error inpolygon(ArrayRef<f64> xq, ArrayRef<f64> yq, ArrayRef<f64> xv,
                              ArrayRef<f64> yv, MutByteRef out) noexcept;

// ============================================================================
// 2. Convex Hull, Shrink Boundary & 2D Delaunay Triangulation
// ============================================================================

/// 2D convex hull via Andrew's monotone chain.
/// Returns 0-based vertex indices in CCW order with the start vertex repeated at the end.
[[nodiscard]] Result<Array<usize>> convhull(ArrayRef<f64> x, ArrayRef<f64> y,
                                            Allocator* alloc = nullptr);

/// 2D shrink-factor boundary (`shrink` in `[0, 1]`; `0` => convex hull, `1` => tightest boundary).
/// Returns 0-based vertex indices forming a closed loop.
[[nodiscard]] Result<Array<usize>> boundary(ArrayRef<f64> x, ArrayRef<f64> y, f64 shrink = 0.5,
                                            Allocator* alloc = nullptr);

struct Triangle {
    usize v0 = 0;
    usize v1 = 0;
    usize v2 = 0;
};

/// 2D Delaunay triangulation returning 0-based CCW vertex index triples.
[[nodiscard]] Result<Array<Triangle>> delaunay(ArrayRef<f64> x, ArrayRef<f64> y,
                                               Allocator* alloc = nullptr);

// ============================================================================
// 3. Scattered Data Interpolation (2D griddata & ND nearest)
// ============================================================================

enum class ScatteredMethod : u8 {
    Linear = 0,
    Nearest = 1,
    Natural = 2,
    Cubic = 3,
    BiharmonicV4 = 4,
};

/// 2D scattered data interpolation at query points `(xq, yq)`.
/// Coincident sample points are averaged automatically. Out-of-hull linear queries yield NaN.
[[nodiscard]] Error griddata(ArrayRef<f64> x, ArrayRef<f64> y, ArrayRef<f64> v, ArrayRef<f64> xq,
                             ArrayRef<f64> yq, MutArrayRef<f64> out, Allocator* alloc = nullptr);

[[nodiscard]] Error griddata(ArrayRef<f64> x, ArrayRef<f64> y, ArrayRef<f64> v, ArrayRef<f64> xq,
                             ArrayRef<f64> yq, ScatteredMethod method, MutArrayRef<f64> out,
                             Allocator* alloc = nullptr);

/// ND nearest-neighbor scattered interpolation.
/// `x` has shape `(m x dims)` (column-major), `v` has length `m`, `xi` has shape `(k x dims)`,
/// `out` has length `>= k`.
[[nodiscard]] Error griddatan_nearest(MatRef<f64> x, ArrayRef<f64> v, MatRef<f64> xi,
                                      MutArrayRef<f64> out) noexcept;

// ============================================================================
// 4. 2D Histogram Binning
// ============================================================================

/// Bins 2D samples `(x, y)` into column-major `out` of shape `(xedges.size() - 1) x (yedges.size() - 1)`,
/// where `out(i, j)` counts samples falling in x-bin `i` and y-bin `j` (matching MATLAB `histcounts2`).
/// Requires strictly increasing finite `xedges` and `yedges` (length >= 2).
/// Rightmost bin edges are inclusive; non-finite or out-of-range samples are ignored.
[[nodiscard]] Error histcounts2(ArrayRef<f64> x, ArrayRef<f64> y, ArrayRef<f64> xedges,
                                ArrayRef<f64> yedges, MutMatRef<f64> out) noexcept;

// ============================================================================
// 5. Linear Assignment / Bipartite Matching (Jonker-Volgenant Hungarian)
// ============================================================================

struct PairIndex {
    usize row = 0;
    usize col = 0;
};

struct MatchpairsResult {
    Array<PairIndex> matches;
    Array<usize> unmatched_rows;
    Array<usize> unmatched_cols;

    MatchpairsResult() noexcept = default;
    explicit MatchpairsResult(Allocator* alloc) noexcept
        : matches(alloc), unmatched_rows(alloc), unmatched_cols(alloc) {}
};

/// Solves rectangular linear assignment on column-major `cost` of shape `(rows x cols)`
/// with per-row/per-col unmatched penalty `cost_unmatched` (0-based indices in output).
[[nodiscard]] Result<MatchpairsResult> matchpairs(MatRef<f64> cost, f64 cost_unmatched,
                                                  bool maximize = false,
                                                  Allocator* alloc = nullptr);

} // namespace stem::geom
