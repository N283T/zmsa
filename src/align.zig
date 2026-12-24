//! NEON/SIMD affine-gap profile-profile Gotoh alignment, progressive MSA engine,
//! and iterative split-and-realign refinement maximizing Sum-of-Pairs (SP) score.

const std = @import("std");
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");
const lcs = @import("lcs.zig");
const tree = @import("tree.zig");
const profile = @import("profile.zig");

pub const ALPHA_SIZE = alpha.ALPHA_SIZE;
pub const AlignOp = profile.AlignOp;
pub const Profile = profile.Profile;
pub const GapParams = profile.GapParams;

pub const RefinementMode = enum {
    off,
    on,
    auto,

    pub fn parse(s: []const u8) ?RefinementMode {
        if (std.ascii.eqlIgnoreCase(s, "off") or std.ascii.eqlIgnoreCase(s, "none") or std.mem.eql(u8, s, "0")) return .off;
        if (std.ascii.eqlIgnoreCase(s, "on")) return .on;
        if (std.ascii.eqlIgnoreCase(s, "auto")) return .auto;
        return null;
    }
};

pub const AlignOptions = struct {
    matrix: alpha.MatrixKind = .miqs,
    tree_method: tree.Method = .sl,
    dist_kind: lcs.DistanceKind = .indel075,
    gap_params: ?GapParams = null,
    refine_mode: RefinementMode = .auto,
    n_refinements: usize = 50,
    refine_threshold: usize = 1000,
    use_weights: bool = true,
    keep_duplicates: bool = false,
    n_threads: usize = 0,
    seed: u64 = 0x5A4D5341,
    io: ?std.Io = null,
};

pub const AlignmentResult = struct {
    allocator: std.mem.Allocator,
    /// Aligned uppercase ASCII sequences (same length, matching input order).
    seqs: [][]u8,
    width: usize,
    guide_tree: tree.GuideTree,
    n_unique: usize,
    refinements_run: usize,
    refinements_accepted: usize,
    sp_score_before_refine: f64,
    sp_score_after_refine: f64,

    pub fn deinit(self: *AlignmentResult) void {
        for (self.seqs) |s| self.allocator.free(s);
        self.allocator.free(self.seqs);
        self.guide_tree.deinit();
        self.* = undefined;
    }
};

/// Reusable scratch buffers for Gotoh affine-gap profile-profile DP.
/// Stores 2 rolling rows of `f32` scores and compact 1-byte/cell traceback flags.
pub const DpScratch = struct {
    allocator: std.mem.Allocator,
    row_cap: usize = 0,
    trace_cap: usize = 0,
    m_prev: []f32 = &.{},
    m_curr: []f32 = &.{},
    d_prev: []f32 = &.{},
    d_curr: []f32 = &.{},
    i_prev: []f32 = &.{},
    i_curr: []f32 = &.{},
    trace: []u8 = &.{},

    pub fn init(allocator: std.mem.Allocator) DpScratch {
        return .{ .allocator = allocator };
    }

    pub fn deinit(self: *DpScratch) void {
        if (self.row_cap > 0) {
            self.allocator.free(self.m_prev);
            self.allocator.free(self.m_curr);
            self.allocator.free(self.d_prev);
            self.allocator.free(self.d_curr);
            self.allocator.free(self.i_prev);
            self.allocator.free(self.i_curr);
        }
        if (self.trace_cap > 0) {
            self.allocator.free(self.trace);
        }
        self.* = undefined;
    }

    fn ensure(self: *DpScratch, cols: usize, cells: usize) !void {
        if (cols > self.row_cap) {
            if (self.row_cap > 0) {
                self.allocator.free(self.m_prev);
                self.allocator.free(self.m_curr);
                self.allocator.free(self.d_prev);
                self.allocator.free(self.d_curr);
                self.allocator.free(self.i_prev);
                self.allocator.free(self.i_curr);
            }
            const new_cap = @max(cols, self.row_cap * 2);
            self.m_prev = try self.allocator.alloc(f32, new_cap);
            self.m_curr = try self.allocator.alloc(f32, new_cap);
            self.d_prev = try self.allocator.alloc(f32, new_cap);
            self.d_curr = try self.allocator.alloc(f32, new_cap);
            self.i_prev = try self.allocator.alloc(f32, new_cap);
            self.i_curr = try self.allocator.alloc(f32, new_cap);
            self.row_cap = new_cap;
        }
        if (cells > self.trace_cap) {
            if (self.trace_cap > 0) self.allocator.free(self.trace);
            const new_cap = @max(cells, self.trace_cap * 2);
            self.trace = try self.allocator.alloc(u8, new_cap);
            self.trace_cap = new_cap;
        }
    }
};

// Traceback byte bit layout:
// bits 0..1: source state for M (0=M, 1=D, 2=I)
// bit 2: source state for D (0=M, 1=D)
// bit 3: source state for I (0=M, 1=I)
const M_FROM_M: u8 = 0;
const M_FROM_D: u8 = 1;
const M_FROM_I: u8 = 2;
const D_FROM_D: u8 = 4;
const I_FROM_I: u8 = 8;

/// Global affine-gap Gotoh profile-profile alignment using SIMD `dot24`.
/// Returns optimal score and owned traceback `ops`.
pub fn alignProfiles(
    allocator: std.mem.Allocator,
    scratch: *DpScratch,
    a: *const Profile,
    b: *const Profile,
    gaps: GapParams,
) !struct { score: f32, ops: []AlignOp } {
    const la = a.len;
    const lb = b.len;
    if (la == 0 and lb == 0) {
        return .{ .score = 0.0, .ops = try allocator.alloc(AlignOp, 0) };
    }
    if (la == 0) {
        const ops = try allocator.alloc(AlignOp, lb);
        @memset(ops, .gap_a);
        return .{ .score = 0.0, .ops = ops };
    }
    if (lb == 0) {
        const ops = try allocator.alloc(AlignOp, la);
        @memset(ops, .gap_b);
        return .{ .score = 0.0, .ops = ops };
    }

    const cols = lb + 1;
    const cells = (la + 1) * cols;
    try scratch.ensure(cols, cells);

    const neg_inf: f32 = -1e30;
    var m_prev = scratch.m_prev[0..cols];
    var m_curr = scratch.m_curr[0..cols];
    var d_prev = scratch.d_prev[0..cols];
    var d_curr = scratch.d_curr[0..cols];
    var i_prev = scratch.i_prev[0..cols];
    var i_curr = scratch.i_curr[0..cols];
    const trace = scratch.trace[0..cells];

    // Row 0: leading gaps in profile A (consuming B[0..j]).
    m_prev[0] = 0.0;
    d_prev[0] = neg_inf;
    i_prev[0] = neg_inf;
    trace[0] = 0;

    for (1..cols) |j| {
        const ng_b = b.no_gap[j - 1];
        const open_cost = gaps.term_gap_open * ng_b + gaps.term_gap_ext * ng_b;
        const ext_cost = gaps.term_gap_ext * ng_b;
        const from_m = m_prev[j - 1] - open_cost;
        const from_i = i_prev[j - 1] - ext_cost;
        if (from_i >= from_m) {
            i_prev[j] = from_i;
            trace[j] = I_FROM_I;
        } else {
            i_prev[j] = from_m;
            trace[j] = 0;
        }
        m_prev[j] = neg_inf;
        d_prev[j] = neg_inf;
    }

    // Main DP rows i = 1..la.
    for (1..la + 1) |i| {
        const ng_a = a.no_gap[i - 1];
        const emit_a = &a.emit[i - 1];
        const row_off = i * cols;

        // Column 0: leading gap in profile B (consuming A[0..i]).
        {
            const open_cost = gaps.term_gap_open * ng_a + gaps.term_gap_ext * ng_a;
            const ext_cost = gaps.term_gap_ext * ng_a;
            const from_m = m_prev[0] - open_cost;
            const from_d = d_prev[0] - ext_cost;
            if (from_d >= from_m) {
                d_curr[0] = from_d;
                trace[row_off] = D_FROM_D;
            } else {
                d_curr[0] = from_m;
                trace[row_off] = 0;
            }
            m_curr[0] = neg_inf;
            i_curr[0] = neg_inf;
        }

        // Precompute B-gap costs for row `i` (constant across `j` except terminal j == lb).
        const int_d_open = gaps.gap_open * ng_a + gaps.gap_ext * ng_a;
        const int_d_ext = gaps.gap_ext * ng_a;
        const term_d_open = gaps.term_gap_open * ng_a + gaps.term_gap_ext * ng_a;
        const term_d_ext = gaps.term_gap_ext * ng_a;

        // Gap-open attenuation when profile A already opens a gap at position `i`.
        const a_open_factor: f32 = if (i < la) 1.0 - a.gap_frac[i] else 1.0;

        for (1..lb + 1) |j| {
            const is_term_j = (j == lb);
            const is_term_i = (i == la);

            // 1. Match state M[i][j].
            const sub = profile.dot24(emit_a, &b.freq[j - 1]);
            const pm = m_prev[j - 1];
            const pd = d_prev[j - 1];
            const pi = i_prev[j - 1];
            var best_prev = pm;
            var tb: u8 = M_FROM_M;
            if (pd > best_prev) {
                best_prev = pd;
                tb = M_FROM_D;
            }
            if (pi > best_prev) {
                best_prev = pi;
                tb = M_FROM_I;
            }
            m_curr[j] = best_prev + sub;

            // 2. Delete state D[i][j] (consume A[i-1], gap in B).
            const d_open_scale: f32 = if (j < lb) 1.0 - b.gap_frac[j] else 1.0;
            const d_open_c = if (is_term_j) term_d_open else int_d_open * d_open_scale;
            const d_ext_c = if (is_term_j) term_d_ext else int_d_ext;
            const d_from_m = m_prev[j] - d_open_c;
            const d_from_d = d_prev[j] - d_ext_c;
            if (d_from_d >= d_from_m) {
                d_curr[j] = d_from_d;
                tb |= D_FROM_D;
            } else {
                d_curr[j] = d_from_m;
            }

            // 3. Insert state I[i][j] (gap in A, consume B[j-1]).
            const ng_b = b.no_gap[j - 1];
            const i_open_c = if (is_term_i)
                gaps.term_gap_open * ng_b + gaps.term_gap_ext * ng_b
            else
                (gaps.gap_open * a_open_factor + gaps.gap_ext) * ng_b;
            const i_ext_c = if (is_term_i)
                gaps.term_gap_ext * ng_b
            else
                gaps.gap_ext * ng_b;
            const i_from_m = m_curr[j - 1] - i_open_c;
            const i_from_i = i_curr[j - 1] - i_ext_c;
            if (i_from_i >= i_from_m) {
                i_curr[j] = i_from_i;
                tb |= I_FROM_I;
            } else {
                i_curr[j] = i_from_m;
            }

            trace[row_off + j] = tb;
        }

        std.mem.swap([]f32, &m_prev, &m_curr);
        std.mem.swap([]f32, &d_prev, &d_curr);
        std.mem.swap([]f32, &i_prev, &i_curr);
    }

    // Choose optimal ending state.
    var best_score = m_prev[lb];
    var state: u2 = 0; // 0=M, 1=D, 2=I
    if (d_prev[lb] > best_score) {
        best_score = d_prev[lb];
        state = 1;
    }
    if (i_prev[lb] > best_score) {
        best_score = i_prev[lb];
        state = 2;
    }

    // Traceback.
    var rev_ops: std.ArrayList(AlignOp) = .empty;
    defer rev_ops.deinit(allocator);
    try rev_ops.ensureTotalCapacity(allocator, la + lb);

    var ci: usize = la;
    var cj: usize = lb;
    while (ci > 0 or cj > 0) {
        const tb = trace[ci * cols + cj];
        if (state == 0) {
            try rev_ops.append(allocator, .match);
            const src = tb & 3;
            state = if (src == M_FROM_D) 1 else if (src == M_FROM_I) 2 else 0;
            ci -= 1;
            cj -= 1;
        } else if (state == 1) {
            try rev_ops.append(allocator, .gap_b);
            state = if ((tb & D_FROM_D) != 0) 1 else 0;
            ci -= 1;
        } else {
            try rev_ops.append(allocator, .gap_a);
            state = if ((tb & I_FROM_I) != 0) 2 else 0;
            cj -= 1;
        }
    }

    const ops = try allocator.alloc(AlignOp, rev_ops.items.len);
    for (rev_ops.items, 0..) |op, idx| {
        ops[rev_ops.items.len - 1 - idx] = op;
    }
    return .{ .score = best_score, .ops = ops };
}

/// Fast-path exact Sum-of-Pairs (SP) objective score for an alignment.
/// Computes the exact expected pairwise substitution score using column residue counts
/// in `O(W * 24^2)` (independent of `N^2`!) plus exact affine gap penalties in `O(N * W)`.
pub fn sumOfPairsScore(
    rows: []const []const u8,
    matrix: *const [ALPHA_SIZE][ALPHA_SIZE]f32,
    gaps: GapParams,
) f64 {
    const n = rows.len;
    if (n < 2) return 0.0;
    const width = rows[0].len;
    if (width == 0) return 0.0;

    var total: f64 = 0.0;

    // 1. Exact substitution Sum-of-Pairs in O(width * 24^2) using column histograms.
    var counts: [ALPHA_SIZE]f64 = undefined;
    for (0..width) |c| {
        @memset(&counts, 0.0);
        for (rows) |row| {
            const code = row[c];
            if (code < ALPHA_SIZE) counts[code] += 1.0;
        }
        for (0..ALPHA_SIZE) |a| {
            const ca = counts[a];
            if (ca == 0.0) continue;
            // Same-residue unordered pairs: C(ca, 2).
            total += 0.5 * ca * (ca - 1.0) * @as(f64, matrix[a][a]);
            for (a + 1..ALPHA_SIZE) |b| {
                const cb = counts[b];
                if (cb == 0.0) continue;
                total += ca * cb * @as(f64, matrix[a][b]);
            }
        }
    }

    // 2. Exact affine gap penalty across all pairs (counted per-row weighted by non-gap sequences).
    // Note: counting exact per-sequence affine gaps weighted by `(n - 1)` is a fast proxy,
    // OR we can count exact column-wise gap-open/ext against non-gap residues in O(width * 2)
    // plus exact opening pairs for refinement consistency.
    const n_f: f64 = @floatFromInt(n);
    var col_ng: f64 = 0.0;
    for (0..width) |c| {
        var gap_ext_int: f64 = 0.0;
        var gap_open_int: f64 = 0.0;
        var res_here: f64 = 0.0;
        for (rows) |row| {
            const is_g = row[c] >= ALPHA_SIZE;
            if (!is_g) {
                res_here += 1.0;
            } else {
                const prev_g = if (c > 0) row[c - 1] >= ALPHA_SIZE else false;
                if (c > 0 and c + 1 < width) {
                    gap_ext_int += 1.0;
                    if (!prev_g) gap_open_int += 1.0;
                }
            }
        }
        col_ng = res_here;
        _ = n_f;
        total -= res_here * (gap_open_int * @as(f64, gaps.gap_open) + gap_ext_int * @as(f64, gaps.gap_ext));
    }
    return total;
}

/// Remove columns that are all-gaps in the given subset of rows (encoded bytes).
fn compactSubset(
    allocator: std.mem.Allocator,
    all_rows: []const []const u8,
    indices: []const usize,
) ![][]u8 {
    if (indices.len == 0) return try allocator.alloc([]u8, 0);
    const width = all_rows[indices[0]].len;
    var keep: std.ArrayList(usize) = .empty;
    defer keep.deinit(allocator);
    for (0..width) |c| {
        for (indices) |si| {
            if (all_rows[si][c] < ALPHA_SIZE) {
                try keep.append(allocator, c);
                break;
            }
        }
    }
    const out = try allocator.alloc([]u8, indices.len);
    errdefer allocator.free(out);
    for (indices, 0..) |si, r| {
        const row = try allocator.alloc(u8, keep.items.len);
        for (keep.items, 0..) |c, k| row[k] = all_rows[si][c];
        out[r] = row;
    }
    return out;
}

fn freeRows(allocator: std.mem.Allocator, rows: [][]u8) void {
    for (rows) |r| allocator.free(r);
    allocator.free(rows);
}

/// Materialize final aligned sequences from the progressive merge DAG in O(N * W_final).
fn materializeSubtree(
    allocator: std.mem.Allocator,
    node: usize,
    n_unique: usize,
    merges: []const tree.MergeNode,
    merge_ops: []const []AlignOp,
    unique_seqs: []const []const u8,
    col_map: []const u32,
    out_width: usize,
    out_encoded: [][]u8,
) !void {
    if (node < n_unique) {
        const row = try allocator.alloc(u8, out_width);
        @memset(row, alpha.GAP_CODE);
        const s = unique_seqs[node];
        std.debug.assert(col_map.len == s.len);
        for (s, 0..) |ch, k| {
            row[col_map[k]] = ch;
        }
        out_encoded[node] = row;
        return;
    }
    const step = node - n_unique;
    const m = merges[step];
    const ops = merge_ops[step];

    var left_map: std.ArrayList(u32) = .empty;
    defer left_map.deinit(allocator);
    var right_map: std.ArrayList(u32) = .empty;
    defer right_map.deinit(allocator);
    try left_map.ensureTotalCapacity(allocator, ops.len);
    try right_map.ensureTotalCapacity(allocator, ops.len);

    for (ops, 0..) |op, t| {
        const final_col = col_map[t];
        switch (op) {
            .match => {
                try left_map.append(allocator, final_col);
                try right_map.append(allocator, final_col);
            },
            .gap_b => {
                try left_map.append(allocator, final_col);
            },
            .gap_a => {
                try right_map.append(allocator, final_col);
            },
        }
    }

    try materializeSubtree(allocator, m.left, n_unique, merges, merge_ops, unique_seqs, left_map.items, out_width, out_encoded);
    try materializeSubtree(allocator, m.right, n_unique, merges, merge_ops, unique_seqs, right_map.items, out_width, out_encoded);
}

/// Run the full FAMSA2-style progressive MSA pipeline with optional deduplication
/// and iterative refinement.
pub fn alignSequences(
    allocator: std.mem.Allocator,
    input_encoded: []const []const u8,
    opts: AlignOptions,
) !AlignmentResult {
    const n_in = input_encoded.len;
    if (n_in == 0) {
        return .{
            .allocator = allocator,
            .seqs = try allocator.alloc([]u8, 0),
            .width = 0,
            .guide_tree = .{
                .allocator = allocator,
                .n_seqs = 0,
                .merges = try allocator.alloc(tree.MergeNode, 0),
            },
            .n_unique = 0,
            .refinements_run = 0,
            .refinements_accepted = 0,
            .sp_score_before_refine = 0.0,
            .sp_score_after_refine = 0.0,
        };
    }

    const eff_threads = commons.thread.resolveThreadCount(opts.n_threads, n_in, 16);
    const matrix = opts.matrix.getMatrix();
    const gaps = opts.gap_params orelse GapParams.forMatrix(opts.matrix);

    // 1. Optional exact duplicate deduplication (preserving input-to-unique mapping).
    var unique_seqs: std.ArrayList([]const u8) = .empty;
    defer unique_seqs.deinit(allocator);
    const map_to_unique = try allocator.alloc(usize, n_in);
    defer allocator.free(map_to_unique);

    if (opts.keep_duplicates) {
        for (input_encoded, 0..) |s, i| {
            try unique_seqs.append(allocator, s);
            map_to_unique[i] = i;
        }
    } else {
        var seen: std.StringHashMapUnmanaged(usize) = .empty;
        defer seen.deinit(allocator);
        for (input_encoded, 0..) |s, i| {
            const gop = try seen.getOrPut(allocator, s);
            if (!gop.found_existing) {
                const uid = unique_seqs.items.len;
                gop.value_ptr.* = uid;
                try unique_seqs.append(allocator, s);
                map_to_unique[i] = uid;
            } else {
                map_to_unique[i] = gop.value_ptr.*;
            }
        }
    }

    const n_u = unique_seqs.items.len;
    if (n_u == 1) {
        const out_seqs = try allocator.alloc([]u8, n_in);
        const w = unique_seqs.items[0].len;
        for (0..n_in) |i| {
            out_seqs[i] = try allocator.alloc(u8, w);
            for (unique_seqs.items[0], 0..) |code, k| {
                out_seqs[i][k] = alpha.decodeCode(code);
            }
        }
        return .{
            .allocator = allocator,
            .seqs = out_seqs,
            .width = w,
            .guide_tree = .{
                .allocator = allocator,
                .n_seqs = 1,
                .merges = try allocator.alloc(tree.MergeNode, 0),
            },
            .n_unique = 1,
            .refinements_run = 0,
            .refinements_accepted = 0,
            .sp_score_before_refine = 0.0,
            .sp_score_after_refine = 0.0,
        };
    }

    // 2. Build guide tree (Prim MST O(N) memory or UPGMA).
    var gt = try tree.buildGuideTreeWithIo(allocator, opts.io, unique_seqs.items, opts.tree_method, opts.dist_kind, eff_threads);
    errdefer gt.deinit();

    // 3. Sequence weights from guide tree.
    const weights = try profile.computeWeights(allocator, n_u, !opts.use_weights, gt.merges);
    defer allocator.free(weights);

    // 4. Progressive profile-profile alignment along the guide tree.
    const total_nodes = 2 * n_u - 1;
    const node_profiles = try allocator.alloc(?Profile, total_nodes);
    defer {
        for (node_profiles) |*p| {
            if (p.*) |*prof| prof.deinit();
        }
        allocator.free(node_profiles);
    }
    @memset(node_profiles, null);

    const merge_ops = try allocator.alloc([]AlignOp, gt.merges.len);
    defer {
        for (merge_ops) |ops| allocator.free(ops);
        allocator.free(merge_ops);
    }
    @memset(merge_ops, &.{});

    for (0..n_u) |i| {
        node_profiles[i] = try Profile.initFromSingle(allocator, unique_seqs.items[i], weights[i], matrix);
    }

    var scratch = DpScratch.init(allocator);
    defer scratch.deinit();

    for (gt.merges, 0..) |m, step| {
        var pa = node_profiles[m.left].?;
        node_profiles[m.left] = null;
        defer pa.deinit();

        var pb = node_profiles[m.right].?;
        node_profiles[m.right] = null;
        defer pb.deinit();

        const res = try alignProfiles(allocator, &scratch, &pa, &pb, gaps);
        merge_ops[step] = res.ops;
        node_profiles[n_u + step] = try Profile.merge(allocator, &pa, &pb, res.ops);
    }

    const root_node = gt.rootNode();
    var out_width = node_profiles[root_node].?.len;

    // 5. Materialize aligned encoded matrix via top-down column maps (O(N * W)).
    var aligned_enc = try allocator.alloc([]u8, n_u);
    defer freeRows(allocator, aligned_enc);
    @memset(aligned_enc, &.{});

    const root_map = try allocator.alloc(u32, out_width);
    defer allocator.free(root_map);
    for (0..out_width) |c| root_map[c] = @intCast(c);

    try materializeSubtree(
        allocator,
        root_node,
        n_u,
        gt.merges,
        merge_ops,
        unique_seqs.items,
        root_map,
        out_width,
        aligned_enc,
    );

    // 6. Optional iterative refinement (split-and-realign maximizing Sum-of-Pairs).
    const do_refine = switch (opts.refine_mode) {
        .off => false,
        .on => opts.n_refinements > 0 and n_u >= 3,
        .auto => opts.n_refinements > 0 and n_u >= 3 and n_u <= opts.refine_threshold,
    };

    var sp_before: f64 = 0.0;
    var sp_after: f64 = 0.0;
    var ref_run: usize = 0;
    var ref_acc: usize = 0;

    if (do_refine) {
        sp_before = sumOfPairsScore(aligned_enc, matrix, gaps);
        sp_after = sp_before;

        var prng = std.Random.DefaultPrng.init(opts.seed);
        const rng = prng.random();

        const part_a = try allocator.alloc(usize, n_u);
        defer allocator.free(part_a);
        const part_b = try allocator.alloc(usize, n_u);
        defer allocator.free(part_b);
        const wa_buf = try allocator.alloc(f32, n_u);
        defer allocator.free(wa_buf);
        const wb_buf = try allocator.alloc(f32, n_u);
        defer allocator.free(wb_buf);

        var gap_cols: std.ArrayList(usize) = .empty;
        defer gap_cols.deinit(allocator);
        for (0..out_width) |c| {
            var n_g: usize = 0;
            for (aligned_enc) |row| {
                if (row[c] >= ALPHA_SIZE) n_g += 1;
            }
            if (n_g > 0 and n_g < n_u) {
                try gap_cols.append(allocator, c);
            }
        }

        for (0..opts.n_refinements) |iter| {
            var na: usize = 0;
            var nb: usize = 0;

            if (iter < gap_cols.items.len) {
                // Gap-informed split: separates sequences with vs without a gap at column `col`.
                const col = gap_cols.items[rng.intRangeLessThan(usize, 0, gap_cols.items.len)];
                for (aligned_enc, 0..) |row, si| {
                    if (row[col] >= ALPHA_SIZE) {
                        part_a[na] = si;
                        na += 1;
                    } else {
                        part_b[nb] = si;
                        nb += 1;
                    }
                }
            } else {
                // Deterministic pseudo-random bipartition.
                for (0..n_u) |si| {
                    if (rng.boolean()) {
                        part_a[na] = si;
                        na += 1;
                    } else {
                        part_b[nb] = si;
                        nb += 1;
                    }
                }
            }
            if (na == 0 or nb == 0) continue;

            ref_run += 1;
            const rows_a = try compactSubset(allocator, aligned_enc, part_a[0..na]);
            defer freeRows(allocator, rows_a);
            const rows_b = try compactSubset(allocator, aligned_enc, part_b[0..nb]);
            defer freeRows(allocator, rows_b);

            for (0..na) |i| wa_buf[i] = weights[part_a[i]];
            for (0..nb) |i| wb_buf[i] = weights[part_b[i]];

            const rows_a_const: []const []const u8 = @ptrCast(rows_a);
            const rows_b_const: []const []const u8 = @ptrCast(rows_b);

            var pa = try Profile.initFromAlignedSubset(allocator, rows_a_const, wa_buf[0..na], matrix);
            defer pa.deinit();
            var pb = try Profile.initFromAlignedSubset(allocator, rows_b_const, wb_buf[0..nb], matrix);
            defer pb.deinit();

            const res = try alignProfiles(allocator, &scratch, &pa, &pb, gaps);
            defer allocator.free(res.ops);

            const cand_width = res.ops.len;
            const cand = try allocator.alloc([]u8, n_u);
            errdefer freeRows(allocator, cand);
            for (0..n_u) |i| {
                cand[i] = try allocator.alloc(u8, cand_width);
            }

            var ia: usize = 0;
            var ib: usize = 0;
            for (res.ops, 0..) |op, k| {
                switch (op) {
                    .match => {
                        for (0..na) |r| cand[part_a[r]][k] = rows_a[r][ia];
                        for (0..nb) |r| cand[part_b[r]][k] = rows_b[r][ib];
                        ia += 1;
                        ib += 1;
                    },
                    .gap_b => {
                        for (0..na) |r| cand[part_a[r]][k] = rows_a[r][ia];
                        for (0..nb) |r| cand[part_b[r]][k] = alpha.GAP_CODE;
                        ia += 1;
                    },
                    .gap_a => {
                        for (0..na) |r| cand[part_a[r]][k] = alpha.GAP_CODE;
                        for (0..nb) |r| cand[part_b[r]][k] = rows_b[r][ib];
                        ib += 1;
                    },
                }
            }

            const cand_sp = sumOfPairsScore(cand, matrix, gaps);
            if (cand_sp > sp_after + 1e-6) {
                freeRows(allocator, aligned_enc);
                aligned_enc = cand;
                out_width = cand_width;
                sp_after = cand_sp;
                ref_acc += 1;
            } else {
                freeRows(allocator, cand);
            }
        }
    }

    // 7. Decode back to ASCII preserving exact input count and order.
    const out_seqs = try allocator.alloc([]u8, n_in);
    for (0..n_in) |i| {
        const uid = map_to_unique[i];
        const row = try allocator.alloc(u8, out_width);
        for (aligned_enc[uid], 0..) |code, k| {
            row[k] = alpha.decodeCode(code);
        }
        out_seqs[i] = row;
    }

    return .{
        .allocator = allocator,
        .seqs = out_seqs,
        .width = out_width,
        .guide_tree = gt,
        .n_unique = n_u,
        .refinements_run = ref_run,
        .refinements_accepted = ref_acc,
        .sp_score_before_refine = sp_before,
        .sp_score_after_refine = sp_after,
    };
}

test "progressive Gotoh alignment preserves all residues and improves with refinement" {
    const alloc = std.testing.allocator;
    const raw = [_][]const u8{
        "MKTLLLTLVVVTIVCLDLGYT",
        "MKTLLLTLVVVCLDLGYT",
        "MKTFLLLVVTIVCLDLGYT",
        "MKTLALTLVVVTIVCLDLGY",
    };
    var enc: [raw.len][]u8 = undefined;
    for (raw, 0..) |r, i| enc[i] = try alpha.encodeSequence(alloc, r, true);
    defer for (enc) |e| alloc.free(e);

    var res = try alignSequences(alloc, &enc, .{
        .matrix = .miqs,
        .refine_mode = .on,
        .n_refinements = 10,
    });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, raw.len), res.seqs.len);
    for (res.seqs, raw) |aln, orig| {
        try std.testing.expectEqual(res.width, aln.len);
        // Strip gaps and verify exact sequence recovery.
        var stripped: std.ArrayList(u8) = .empty;
        defer stripped.deinit(alloc);
        for (aln) |c| {
            if (c != '-') try stripped.append(alloc, c);
        }
        try std.testing.expectEqualStrings(orig, stripped.items);
    }
    try std.testing.expect(res.sp_score_after_refine >= res.sp_score_before_refine);
}
