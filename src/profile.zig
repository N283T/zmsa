//! Weighted protein sequence profiles with precomputed substitution scores
//! for NEON/AVX2 SIMD profile-profile affine-gap alignment.

const std = @import("std");
const alpha = @import("alphabet.zig");

pub const ALPHA_SIZE = alpha.ALPHA_SIZE;

pub const GapParams = struct {
    gap_open: f32 = 14.85,
    gap_ext: f32 = 1.25,
    term_gap_open: f32 = 0.66,
    term_gap_ext: f32 = 0.66,

    pub fn forMatrix(mk: alpha.MatrixKind) GapParams {
        return .{
            .gap_open = mk.defaultGapOpen(),
            .gap_ext = mk.defaultGapExt(),
            .term_gap_open = mk.defaultTermGapOpen(),
            .term_gap_ext = mk.defaultTermGapExt(),
        };
    }
};

/// Traceback edit operation for merging profile A (left) and profile B (right).
pub const AlignOp = enum(u2) {
    /// Consume one column from A and one column from B.
    match = 0,
    /// Consume one column from A, insert a gap column in B.
    gap_b = 1,
    /// Insert a gap column in A, consume one column from B.
    gap_a = 2,
};

/// Column-major / aligned profile representation.
/// For every column `c`, `freq[c]` stores weighted residue frequencies (summing
/// to `non_gap_frac[c] <= 1.0`), and `emit[c]` stores the precomputed expected
/// substitution score vector: `emit[c][b] = sum_a freq[c][a] * M[a][b]`.
/// Because `M` is symmetric, the exact profile-profile match score between
/// column `i` of profile A and column `j` of profile B is `dot(A.emit[i], B.freq[j])`
/// — O(24) instead of O(24^2), trivially vectorized with SIMD.
pub const Profile = struct {
    allocator: std.mem.Allocator,
    len: usize,
    total_weight: f32,
    /// Weighted residue frequencies, aligned to 24 floats per column.
    freq: [][ALPHA_SIZE]f32,
    /// Precomputed `M * freq` vectors, 24 floats per column.
    emit: [][ALPHA_SIZE]f32,
    /// Fraction of total weight containing a residue (not gap) in column `c`.
    no_gap: []f32,
    /// Fraction of total weight inside a gap in column `c`.
    gap_frac: []f32,
    /// Fraction of total weight opening a gap at column `c` (res -> gap).
    gap_open: []f32,
    /// Fraction of total weight closing a gap at column `c` (gap -> res).
    gap_close: []f32,

    pub fn deinit(self: *Profile) void {
        self.allocator.free(self.freq);
        self.allocator.free(self.emit);
        self.allocator.free(self.no_gap);
        self.allocator.free(self.gap_frac);
        self.allocator.free(self.gap_open);
        self.allocator.free(self.gap_close);
        self.* = undefined;
    }

    pub fn initFromSingle(
        allocator: std.mem.Allocator,
        seq: []const u8,
        weight: f32,
        matrix: *const [ALPHA_SIZE][ALPHA_SIZE]f32,
    ) !Profile {
        const len = seq.len;
        const freq = try allocator.alloc([ALPHA_SIZE]f32, len);
        errdefer allocator.free(freq);
        const emit = try allocator.alloc([ALPHA_SIZE]f32, len);
        errdefer allocator.free(emit);
        const no_gap = try allocator.alloc(f32, len);
        errdefer allocator.free(no_gap);
        const gap_frac = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_frac);
        const gap_open = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_open);
        const gap_close = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_close);

        for (seq, 0..) |c, i| {
            @memset(&freq[i], 0.0);
            if (c < ALPHA_SIZE) {
                freq[i][c] = 1.0;
                emit[i] = matrix[c];
                no_gap[i] = 1.0;
                gap_frac[i] = 0.0;
            } else {
                @memset(&emit[i], 0.0);
                no_gap[i] = 0.0;
                gap_frac[i] = 1.0;
            }
            gap_open[i] = 0.0;
            gap_close[i] = 0.0;
        }
        // Derive gap open/close indicators for single gapped sequences.
        for (0..len) |i| {
            if (gap_frac[i] > 0.0) {
                if (i > 0 and no_gap[i - 1] > 0.0) gap_open[i] = 1.0;
                if (i + 1 < len and no_gap[i + 1] > 0.0) gap_close[i] = 1.0;
            }
        }

        return .{
            .allocator = allocator,
            .len = len,
            .total_weight = weight,
            .freq = freq,
            .emit = emit,
            .no_gap = no_gap,
            .gap_frac = gap_frac,
            .gap_open = gap_open,
            .gap_close = gap_close,
        };
    }

    /// Build a profile directly from a set of aligned encoded rows and weights.
    /// Useful for iterative refinement (split-and-realign).
    pub fn initFromAlignedSubset(
        allocator: std.mem.Allocator,
        rows: []const []const u8,
        weights: []const f32,
        matrix: *const [ALPHA_SIZE][ALPHA_SIZE]f32,
    ) !Profile {
        if (rows.len == 0) {
            return initFromSingle(allocator, &.{}, 0.0, matrix);
        }
        const len = rows[0].len;
        const freq = try allocator.alloc([ALPHA_SIZE]f32, len);
        errdefer allocator.free(freq);
        const emit = try allocator.alloc([ALPHA_SIZE]f32, len);
        errdefer allocator.free(emit);
        const no_gap = try allocator.alloc(f32, len);
        errdefer allocator.free(no_gap);
        const gap_frac = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_frac);
        const gap_open = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_open);
        const gap_close = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_close);

        for (0..len) |i| @memset(&freq[i], 0.0);
        @memset(no_gap, 0.0);
        @memset(gap_frac, 0.0);
        @memset(gap_open, 0.0);
        @memset(gap_close, 0.0);

        var total_w: f32 = 0.0;
        for (rows, weights) |row, w| {
            total_w += w;
            for (row, 0..) |c, i| {
                if (c < ALPHA_SIZE) {
                    freq[i][c] += w;
                    no_gap[i] += w;
                } else {
                    gap_frac[i] += w;
                    if (i > 0 and row[i - 1] < ALPHA_SIZE) gap_open[i] += w;
                    if (i + 1 < len and row[i + 1] < ALPHA_SIZE) gap_close[i] += w;
                }
            }
        }

        const inv_w: f32 = if (total_w > 0.0) 1.0 / total_w else 0.0;
        for (0..len) |i| {
            for (0..ALPHA_SIZE) |a| {
                freq[i][a] *= inv_w;
            }
            no_gap[i] *= inv_w;
            gap_frac[i] *= inv_w;
            gap_open[i] *= inv_w;
            gap_close[i] *= inv_w;
            computeEmit(&emit[i], &freq[i], matrix);
        }

        return .{
            .allocator = allocator,
            .len = len,
            .total_weight = total_w,
            .freq = freq,
            .emit = emit,
            .no_gap = no_gap,
            .gap_frac = gap_frac,
            .gap_open = gap_open,
            .gap_close = gap_close,
        };
    }

    /// Merge two profiles `a` and `b` according to traceback `ops` in O(L_out * 24).
    /// Consumes neither `a` nor `b`; caller frees them.
    pub fn merge(
        allocator: std.mem.Allocator,
        a: *const Profile,
        b: *const Profile,
        ops: []const AlignOp,
    ) !Profile {
        const len = ops.len;
        const freq = try allocator.alloc([ALPHA_SIZE]f32, len);
        errdefer allocator.free(freq);
        const emit = try allocator.alloc([ALPHA_SIZE]f32, len);
        errdefer allocator.free(emit);
        const no_gap = try allocator.alloc(f32, len);
        errdefer allocator.free(no_gap);
        const gap_frac = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_frac);
        const gap_open = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_open);
        const gap_close = try allocator.alloc(f32, len);
        errdefer allocator.free(gap_close);

        const total_w = a.total_weight + b.total_weight;
        const wa: f32 = if (total_w > 0.0) a.total_weight / total_w else 0.5;
        const wb: f32 = if (total_w > 0.0) b.total_weight / total_w else 0.5;

        var ia: usize = 0;
        var ib: usize = 0;
        var prev_has_a = false;
        var prev_has_b = false;

        for (ops, 0..) |op, k| {
            const next_has_a = if (k + 1 < len) ops[k + 1] != .gap_a else false;
            const next_has_b = if (k + 1 < len) ops[k + 1] != .gap_b else false;

            switch (op) {
                .match => {
                    for (0..ALPHA_SIZE) |c| {
                        freq[k][c] = wa * a.freq[ia][c] + wb * b.freq[ib][c];
                        emit[k][c] = wa * a.emit[ia][c] + wb * b.emit[ib][c];
                    }
                    no_gap[k] = wa * a.no_gap[ia] + wb * b.no_gap[ib];
                    gap_frac[k] = wa * a.gap_frac[ia] + wb * b.gap_frac[ib];
                    gap_open[k] = wa * a.gap_open[ia] + wb * b.gap_open[ib];
                    gap_close[k] = wa * a.gap_close[ia] + wb * b.gap_close[ib];
                    ia += 1;
                    ib += 1;
                    prev_has_a = true;
                    prev_has_b = true;
                },
                .gap_b => {
                    // Column from A, newly inserted gap in B.
                    for (0..ALPHA_SIZE) |c| {
                        freq[k][c] = wa * a.freq[ia][c];
                        emit[k][c] = wa * a.emit[ia][c];
                    }
                    no_gap[k] = wa * a.no_gap[ia];
                    gap_frac[k] = wa * a.gap_frac[ia] + wb;
                    const b_open: f32 = if (prev_has_b) (if (ib > 0) b.no_gap[ib - 1] else 0.0) else 0.0;
                    const b_close: f32 = if (next_has_b) (if (ib < b.len) b.no_gap[ib] else 0.0) else 0.0;
                    gap_open[k] = wa * a.gap_open[ia] + wb * b_open;
                    gap_close[k] = wa * a.gap_close[ia] + wb * b_close;
                    ia += 1;
                    prev_has_a = true;
                    prev_has_b = false;
                },
                .gap_a => {
                    // Newly inserted gap in A, column from B.
                    for (0..ALPHA_SIZE) |c| {
                        freq[k][c] = wb * b.freq[ib][c];
                        emit[k][c] = wb * b.emit[ib][c];
                    }
                    no_gap[k] = wb * b.no_gap[ib];
                    gap_frac[k] = wa + wb * b.gap_frac[ib];
                    const a_open: f32 = if (prev_has_a) (if (ia > 0) a.no_gap[ia - 1] else 0.0) else 0.0;
                    const a_close: f32 = if (next_has_a) (if (ia < a.len) a.no_gap[ia] else 0.0) else 0.0;
                    gap_open[k] = wa * a_open + wb * b.gap_open[ib];
                    gap_close[k] = wa * a_close + wb * b.gap_close[ib];
                    ib += 1;
                    prev_has_a = false;
                    prev_has_b = true;
                },
            }
        }

        return .{
            .allocator = allocator,
            .len = len,
            .total_weight = total_w,
            .freq = freq,
            .emit = emit,
            .no_gap = no_gap,
            .gap_frac = gap_frac,
            .gap_open = gap_open,
            .gap_close = gap_close,
        };
    }
};

/// Compute `emit[b] = sum_a freq[a] * M[a][b]` using linearity over the 24-symbol alphabet.
pub fn computeEmit(
    emit: *[ALPHA_SIZE]f32,
    freq: *const [ALPHA_SIZE]f32,
    matrix: *const [ALPHA_SIZE][ALPHA_SIZE]f32,
) void {
    @memset(emit, 0.0);
    for (0..ALPHA_SIZE) |a| {
        const fa = freq[a];
        if (fa == 0.0) continue;
        const row = &matrix[a];
        for (0..3) |chunk| {
            const off = chunk * 8;
            const rv: @Vector(8, f32) = row[off..][0..8].*;
            const ev: @Vector(8, f32) = emit[off..][0..8].*;
            const fv: @Vector(8, f32) = @splat(fa);
            emit[off..][0..8].* = ev + fv * rv;
        }
    }
}

/// SIMD dot product of two 24-element `f32` profile vectors.
/// Maps directly to NEON `float32x4_t` FMAs on ARM64 and AVX2 on x86_64.
pub inline fn dot24(a: *const [ALPHA_SIZE]f32, b: *const [ALPHA_SIZE]f32) f32 {
    const a0: @Vector(8, f32) = a[0..8].*;
    const a1: @Vector(8, f32) = a[8..16].*;
    const a2: @Vector(8, f32) = a[16..24].*;
    const b0: @Vector(8, f32) = b[0..8].*;
    const b1: @Vector(8, f32) = b[8..16].*;
    const b2: @Vector(8, f32) = b[16..24].*;
    return @reduce(.Add, a0 * b0 + a1 * b1 + a2 * b2);
}

/// Compute simple length-balanced / tree-based sequence weights.
/// Gives closely related sequences slightly lower weight while preserving determinism.
pub fn computeWeights(
    allocator: std.mem.Allocator,
    n_seqs: usize,
    use_uniform: bool,
    merges: ?[]const @import("tree.zig").MergeNode,
) ![]f32 {
    const w = try allocator.alloc(f32, n_seqs);
    if (n_seqs == 0) return w;
    if (use_uniform or merges == null or n_seqs <= 2) {
        @memset(w, 1.0);
        return w;
    }

    // Gerstein-Sonnhammer-Chothia (GSC) style guide-tree weights:
    // accumulate branch length proportionally across subtree leaves.
    @memset(w, 0.0);
    const ms = merges.?;
    const total_nodes = 2 * n_seqs - 1;
    const node_weight = try allocator.alloc(f32, total_nodes);
    defer allocator.free(node_weight);
    @memset(node_weight, 0.0);

    // Traverse top-down from root distributing each branch's distance share.
    const sizes = try allocator.alloc(usize, total_nodes);
    defer allocator.free(sizes);
    for (0..n_seqs) |i| sizes[i] = 1;
    for (ms, 0..) |m, idx| sizes[n_seqs + idx] = m.size;

    const root = total_nodes - 1;
    node_weight[root] = 1.0;

    var idx = ms.len;
    while (idx > 0) {
        idx -= 1;
        const m = ms[idx];
        const parent_node = n_seqs + idx;
        const pw = node_weight[parent_node];
        const half_d: f32 = @floatCast(@max(0.05, m.dist * 0.5));
        const sl: f32 = @floatFromInt(sizes[m.left]);
        const sr: f32 = @floatFromInt(sizes[m.right]);
        const st: f32 = sl + sr;
        // Split parent share and add own branch contribution.
        node_weight[m.left] += pw * (sl / st) + half_d * 0.5;
        node_weight[m.right] += pw * (sr / st) + half_d * 0.5;
    }

    // Normalize mean weight to 1.0 so scoring scales remain stable.
    var sum: f32 = 0.0;
    for (0..n_seqs) |i| {
        w[i] = @max(0.1, node_weight[i]);
        sum += w[i];
    }
    const scale = @as(f32, @floatFromInt(n_seqs)) / @max(sum, 1e-6);
    for (w) |*wi| wi.* *= scale;
    return w;
}

test "profile dot24 matches exact pairwise matrix lookup" {
    const alloc = std.testing.allocator;
    const mat = alpha.MatrixKind.miqs.getMatrix();
    const s1 = [_]u8{ 0, 1, 17 }; // A, R, W
    const s2 = [_]u8{ 0, 11, 18 }; // A, K, Y
    var p1 = try Profile.initFromSingle(alloc, &s1, 1.0, mat);
    defer p1.deinit();
    var p2 = try Profile.initFromSingle(alloc, &s2, 1.0, mat);
    defer p2.deinit();

    for (0..3) |i| {
        for (0..3) |j| {
            const got = dot24(&p1.emit[i], &p2.freq[j]);
            try std.testing.expectApproxEqAbs(mat[s1[i]][s2[j]], got, 1e-5);
        }
    }
}
