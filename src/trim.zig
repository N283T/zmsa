//! MSA trimming (`trimAl`-style `-gt`, `-st`, `-cons`) and alignment statistics
//! (depth, gap fraction, effective sequence count Neff, pairwise identity, Shannon entropy).

const std = @import("std");
const alpha = @import("alphabet.zig");

pub const ALPHA_SIZE = alpha.ALPHA_SIZE;

pub const MsaStats = struct {
    n_seqs: usize,
    n_cols: usize,
    total_cells: usize,
    total_residues: usize,
    total_gaps: usize,
    gap_fraction: f64,
    depth_min: usize,
    depth_mean: f64,
    depth_max: usize,
    /// Effective sequence count at `neff_threshold` identity (sum of 1 / cluster_size).
    neff: f64,
    neff_threshold: f64,
    /// Mean pairwise sequence identity over gap-excluded aligned positions.
    mean_pid: f64,
    min_pid: f64,
    max_pid: f64,
    /// Number of pairs evaluated (exact when `n_seqs <= max_pairs_seqs`, sampled otherwise).
    pairs_sampled: usize,
    mean_entropy: f64,
    conserved_cols_90: usize,
};

pub const TrimOptions = struct {
    /// Minimum fraction of non-gap residues required to keep a column (`0.0 .. 1.0`).
    /// Equivalent to trimAl `-gt`.
    gt: f64 = 0.0,
    /// Minimum normalized residue similarity threshold (`0.0 .. 1.0`).
    /// Equivalent to trimAl `-st`.
    st: f64 = 0.0,
    /// Minimum percentage (`0.0 .. 100.0`) of original columns to retain.
    /// Equivalent to trimAl `-cons`.
    cons: f64 = 0.0,
    /// Scoring matrix used for column similarity (`-st`).
    matrix: alpha.MatrixKind = .blosum62,
    /// If true, never drop columns where sequence 0 (query) has a residue.
    keep_query: bool = false,
};

pub const TrimResult = struct {
    allocator: std.mem.Allocator,
    seqs: [][]u8,
    original_cols: usize,
    kept_cols: usize,
    kept_indices: []usize,

    pub fn deinit(self: *TrimResult) void {
        for (self.seqs) |s| self.allocator.free(s);
        self.allocator.free(self.seqs);
        self.allocator.free(self.kept_indices);
        self.* = undefined;
    }
};

/// Compute pairwise identity (fraction of identical residues over positions where
/// at least one sequence is non-gap? Standard MSA PID: matches / aligned non-gap pairs).
pub fn pairwiseIdentity(a: []const u8, b: []const u8) f64 {
    var matches: usize = 0;
    var compared: usize = 0;
    for (a, b) |ca, cb| {
        if (ca < ALPHA_SIZE and cb < ALPHA_SIZE) {
            compared += 1;
            if (ca == cb) matches += 1;
        }
    }
    if (compared == 0) return 0.0;
    return @as(f64, @floatFromInt(matches)) / @as(f64, @floatFromInt(compared));
}

/// Compute comprehensive MSA statistics on encoded aligned rows (`[0..24]`, `24` = gap).
pub fn computeStats(
    allocator: std.mem.Allocator,
    rows: []const []const u8,
    neff_threshold: f64,
) !MsaStats {
    const n = rows.len;
    const width = if (n > 0) rows[0].len else 0;
    if (n == 0 or width == 0) {
        return .{
            .n_seqs = n,
            .n_cols = width,
            .total_cells = n * width,
            .total_residues = 0,
            .total_gaps = n * width,
            .gap_fraction = if (n * width == 0) 0.0 else 1.0,
            .depth_min = 0,
            .depth_mean = 0.0,
            .depth_max = 0,
            .neff = @floatFromInt(n),
            .neff_threshold = neff_threshold,
            .mean_pid = 0.0,
            .min_pid = 0.0,
            .max_pid = 0.0,
            .pairs_sampled = 0,
            .mean_entropy = 0.0,
            .conserved_cols_90 = 0,
        };
    }

    var total_res: usize = 0;
    var depth_min: usize = n;
    var depth_max: usize = 0;
    var entropy_sum: f64 = 0.0;
    var conserved_90: usize = 0;
    var counts: [ALPHA_SIZE]usize = undefined;

    for (0..width) |c| {
        @memset(&counts, 0);
        var depth: usize = 0;
        for (rows) |row| {
            const code = row[c];
            if (code < ALPHA_SIZE) {
                counts[code] += 1;
                depth += 1;
            }
        }
        total_res += depth;
        if (depth < depth_min) depth_min = depth;
        if (depth > depth_max) depth_max = depth;

        if (depth > 0) {
            const df: f64 = @floatFromInt(depth);
            var h: f64 = 0.0;
            var max_c: usize = 0;
            for (counts) |cnt| {
                if (cnt == 0) continue;
                if (cnt > max_c) max_c = cnt;
                const p = @as(f64, @floatFromInt(cnt)) / df;
                h -= p * @log(p);
            }
            entropy_sum += h;
            if (@as(f64, @floatFromInt(max_c)) / df >= 0.90) {
                conserved_90 += 1;
            }
        }
    }

    const total_cells = n * width;
    const total_gaps = total_cells - total_res;
    const gap_frac = @as(f64, @floatFromInt(total_gaps)) / @as(f64, @floatFromInt(total_cells));
    const depth_mean = @as(f64, @floatFromInt(total_res)) / @as(f64, @floatFromInt(width));
    const mean_entropy = entropy_sum / @as(f64, @floatFromInt(width));

    // Exact Neff and pairwise identity for n <= 600; deterministic sampling for larger MSAs.
    var neff: f64 = 0.0;
    var pid_sum: f64 = 0.0;
    var pid_min: f64 = 1.0;
    var pid_max: f64 = 0.0;
    var pairs_sampled: usize = 0;

    if (n == 1) {
        neff = 1.0;
        pid_min = 1.0;
        pid_max = 1.0;
        pid_sum = 0.0;
    } else if (n <= 600) {
        const neighbors = try allocator.alloc(usize, n);
        defer allocator.free(neighbors);
        @memset(neighbors, 1); // self
        for (0..n) |i| {
            for (i + 1..n) |j| {
                const pid = pairwiseIdentity(rows[i], rows[j]);
                pid_sum += pid;
                if (pid < pid_min) pid_min = pid;
                if (pid > pid_max) pid_max = pid;
                pairs_sampled += 1;
                if (pid >= neff_threshold) {
                    neighbors[i] += 1;
                    neighbors[j] += 1;
                }
            }
        }
        for (neighbors) |k| neff += 1.0 / @as(f64, @floatFromInt(k));
    } else {
        // Deterministic stride-based sample of 250 reference rows to estimate Neff & PID in O(250 * N).
        const n_ref: usize = 250;
        var neff_sum: f64 = 0.0;
        for (0..n_ref) |r| {
            const i = (r * n) / n_ref;
            var k: usize = 1;
            for (0..n) |j| {
                if (i == j) continue;
                const pid = pairwiseIdentity(rows[i], rows[j]);
                pid_sum += pid;
                if (pid < pid_min) pid_min = pid;
                if (pid > pid_max) pid_max = pid;
                pairs_sampled += 1;
                if (pid >= neff_threshold) k += 1;
            }
            neff_sum += 1.0 / @as(f64, @floatFromInt(k));
        }
        neff = neff_sum * (@as(f64, @floatFromInt(n)) / @as(f64, @floatFromInt(n_ref)));
    }

    const mean_pid = if (pairs_sampled > 0) pid_sum / @as(f64, @floatFromInt(pairs_sampled)) else 0.0;
    if (pairs_sampled == 0) {
        pid_min = 0.0;
        pid_max = 0.0;
    }

    return .{
        .n_seqs = n,
        .n_cols = width,
        .total_cells = total_cells,
        .total_residues = total_res,
        .total_gaps = total_gaps,
        .gap_fraction = gap_frac,
        .depth_min = depth_min,
        .depth_mean = depth_mean,
        .depth_max = depth_max,
        .neff = neff,
        .neff_threshold = neff_threshold,
        .mean_pid = mean_pid,
        .min_pid = pid_min,
        .max_pid = pid_max,
        .pairs_sampled = pairs_sampled,
        .mean_entropy = mean_entropy,
        .conserved_cols_90 = conserved_90,
    };
}

/// Compute normalized trimAl-style column residue similarity score in `[0, 1]`
/// using the selected substitution matrix over column residue frequencies.
fn columnSimilarityScore(
    counts: *const [ALPHA_SIZE]usize,
    depth: usize,
    matrix: *const [ALPHA_SIZE][ALPHA_SIZE]f32,
) f64 {
    if (depth <= 1) return 1.0;
    const df: f64 = @floatFromInt(depth);
    var sum_s: f64 = 0.0;
    var sum_max: f64 = 0.0;
    var total_pairs: f64 = 0.0;
    for (0..ALPHA_SIZE) |a| {
        const ca: f64 = @floatFromInt(counts[a]);
        if (ca == 0.0) continue;
        const self_pairs = 0.5 * ca * (ca - 1.0);
        const da: f64 = matrix[a][a];
        sum_s += self_pairs * da;
        sum_max += self_pairs * da;
        total_pairs += self_pairs;
        for (a + 1..ALPHA_SIZE) |b| {
            const cb: f64 = @floatFromInt(counts[b]);
            if (cb == 0.0) continue;
            const pairs = ca * cb;
            const db: f64 = matrix[b][b];
            sum_s += pairs * @as(f64, matrix[a][b]);
            sum_max += pairs * @max(da, db);
            total_pairs += pairs;
        }
    }
    _ = df;
    if (total_pairs <= 0.0 or sum_max <= 0.0) return 0.0;
    return std.math.clamp(sum_s / sum_max, 0.0, 1.0);
}

/// Trim columns from an alignment according to `-gt`, `-st`, and `-cons`.
pub fn trimAlignment(
    allocator: std.mem.Allocator,
    rows: []const []const u8,
    opts: TrimOptions,
) !TrimResult {
    const n = rows.len;
    const width = if (n > 0) rows[0].len else 0;
    if (n == 0 or width == 0) {
        return .{
            .allocator = allocator,
            .seqs = try allocator.alloc([]u8, n),
            .original_cols = width,
            .kept_cols = 0,
            .kept_indices = try allocator.alloc(usize, 0),
        };
    }

    const matrix = opts.matrix.getMatrix();
    const ng_fracs = try allocator.alloc(f64, width);
    defer allocator.free(ng_fracs);
    const sim_scores = try allocator.alloc(f64, width);
    defer allocator.free(sim_scores);
    const keep = try allocator.alloc(bool, width);
    defer allocator.free(keep);

    var counts: [ALPHA_SIZE]usize = undefined;
    var kept_count: usize = 0;

    for (0..width) |c| {
        @memset(&counts, 0);
        var depth: usize = 0;
        for (rows) |row| {
            const code = row[c];
            if (code < ALPHA_SIZE) {
                counts[code] += 1;
                depth += 1;
            }
        }
        const ng = @as(f64, @floatFromInt(depth)) / @as(f64, @floatFromInt(n));
        const sim = columnSimilarityScore(&counts, depth, matrix);
        ng_fracs[c] = ng;
        sim_scores[c] = sim;

        const query_res = opts.keep_query and rows[0][c] < ALPHA_SIZE;
        const pass = query_res or (ng >= opts.gt and sim >= opts.st);
        keep[c] = pass;
        if (pass) kept_count += 1;
    }

    // Enforce `-cons`: retain at least `ceil(width * cons / 100)` highest-scoring columns.
    if (opts.cons > 0.0) {
        const clamped = std.math.clamp(opts.cons, 0.0, 100.0);
        const min_keep: usize = @intFromFloat(@ceil(@as(f64, @floatFromInt(width)) * clamped / 100.0));
        if (kept_count < min_keep) {
            const order = try allocator.alloc(usize, width);
            defer allocator.free(order);
            for (0..width) |i| order[i] = i;

            const Ctx = struct {
                ng: []const f64,
                sim: []const f64,
                fn less(ctx: @This(), a: usize, b: usize) bool {
                    const sa = ctx.ng[a] * 0.5 + ctx.sim[a] * 0.5;
                    const sb = ctx.ng[b] * 0.5 + ctx.sim[b] * 0.5;
                    if (sa != sb) return sa > sb;
                    return a < b;
                }
            };
            std.mem.sort(usize, order, Ctx{ .ng = ng_fracs, .sim = sim_scores }, Ctx.less);
            for (order) |col| {
                if (kept_count >= min_keep) break;
                if (!keep[col]) {
                    keep[col] = true;
                    kept_count += 1;
                }
            }
        }
    }

    const kept_indices = try allocator.alloc(usize, kept_count);
    errdefer allocator.free(kept_indices);
    var k: usize = 0;
    for (0..width) |c| {
        if (keep[c]) {
            kept_indices[k] = c;
            k += 1;
        }
    }

    const out_seqs = try allocator.alloc([]u8, n);
    errdefer {
        for (out_seqs) |s| allocator.free(s);
        allocator.free(out_seqs);
    }
    for (0..n) |i| {
        const row = try allocator.alloc(u8, kept_count);
        for (kept_indices, 0..) |c, j| {
            row[j] = alpha.decodeCode(rows[i][c]);
        }
        out_seqs[i] = row;
    }

    return .{
        .allocator = allocator,
        .seqs = out_seqs,
        .original_cols = width,
        .kept_cols = kept_count,
        .kept_indices = kept_indices,
    };
}

test "trimAlignment -gt, -st, -cons and stats invariants" {
    const alloc = std.testing.allocator;
    const raw = [_][]const u8{
        "A-CD",
        "A-CE",
        "A-CD",
        "A--D",
    };
    var enc: [raw.len][]u8 = undefined;
    for (raw, 0..) |r, i| enc[i] = try alpha.encodeSequence(alloc, r, false);
    defer for (enc) |e| alloc.free(e);

    const stats = try computeStats(alloc, &enc, 0.8);
    try std.testing.expectEqual(@as(usize, 4), stats.n_seqs);
    try std.testing.expectEqual(@as(usize, 4), stats.n_cols);
    try std.testing.expectEqual(@as(usize, 0), stats.depth_min);
    try std.testing.expectEqual(@as(usize, 4), stats.depth_max);
    try std.testing.expect(stats.neff >= 1.0 and stats.neff <= 4.0);
    try std.testing.expect(stats.mean_pid > 0.5);

    var tr = try trimAlignment(alloc, &enc, .{ .gt = 0.75 });
    defer tr.deinit();
    try std.testing.expectEqual(@as(usize, 3), tr.kept_cols);
    try std.testing.expectEqualStrings("ACD", tr.seqs[0]);

    var tr_cons = try trimAlignment(alloc, &enc, .{ .gt = 1.0, .cons = 75.0 });
    defer tr_cons.deinit();
    try std.testing.expectEqual(@as(usize, 3), tr_cons.kept_cols);
}
