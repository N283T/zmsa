//! Guide tree construction: O(N)-memory Prim MST single-linkage and UPGMA.
//!
//! Uses `zbiokit-commons.thread.parallelForRange` for parallel distance updates
//! and exact length-based pruning (`lcs.distanceLowerBound`) during Prim MST.

const std = @import("std");
const commons = @import("zbiokit_commons");
const lcs = @import("lcs.zig");

pub const Method = enum {
    sl,
    upgma,

    pub fn parse(s: []const u8) ?Method {
        if (std.ascii.eqlIgnoreCase(s, "sl") or std.ascii.eqlIgnoreCase(s, "mst") or std.ascii.eqlIgnoreCase(s, "prim")) return .sl;
        if (std.ascii.eqlIgnoreCase(s, "upgma")) return .upgma;
        return null;
    }

    pub fn name(self: Method) []const u8 {
        return switch (self) {
            .sl => "sl (Prim MST)",
            .upgma => "upgma",
        };
    }
};

/// Binary merge step representing internal node `n_seqs + step_idx`.
pub const MergeNode = struct {
    left: usize,
    right: usize,
    dist: f64,
    size: usize,
};

pub const GuideTree = struct {
    allocator: std.mem.Allocator,
    n_seqs: usize,
    /// `n_seqs - 1` merge nodes in bottom-up post-order (`0 .. n_seqs - 2`).
    merges: []MergeNode,
    pruned_pairs: u64 = 0,
    computed_pairs: u64 = 0,

    pub fn deinit(self: *GuideTree) void {
        self.allocator.free(self.merges);
        self.* = undefined;
    }

    pub fn rootNode(self: *const GuideTree) usize {
        if (self.n_seqs == 0) return 0;
        return 2 * self.n_seqs - 2;
    }

    /// Format the guide tree as a Newick string.
    pub fn writeNewick(self: *const GuideTree, w: *std.Io.Writer, labels: []const []const u8) !void {
        if (self.n_seqs == 0) {
            try w.writeAll(";\n");
            return;
        }
        if (self.n_seqs == 1) {
            try w.print("{s}:0;\n", .{labels[0]});
            return;
        }
        try self.writeSubtree(w, self.rootNode(), labels, 0.0);
        try w.writeAll(";\n");
    }

    fn writeSubtree(self: *const GuideTree, w: *std.Io.Writer, node: usize, labels: []const []const u8, parent_height: f64) !void {
        if (node < self.n_seqs) {
            const bl = @max(0.0, parent_height);
            try w.print("{s}:{d:.5}", .{ labels[node], bl });
            return;
        }
        const m = self.merges[node - self.n_seqs];
        const h = m.dist * 0.5;
        try w.writeByte('(');
        try self.writeSubtree(w, m.left, labels, h);
        try w.writeByte(',');
        try self.writeSubtree(w, m.right, labels, h);
        try w.writeByte(')');
        if (node != self.rootNode()) {
            const bl = @max(0.0, parent_height - h);
            try w.print(":{d:.5}", .{bl});
        }
    }
};

const MstEdge = struct {
    u: usize,
    v: usize,
    dist: f64,
};

const DisjointSet = struct {
    parent: []usize,
    rep_node: []usize,
    size: []usize,

    fn init(allocator: std.mem.Allocator, n: usize) !DisjointSet {
        const parent = try allocator.alloc(usize, n);
        const rep_node = try allocator.alloc(usize, n);
        const size = try allocator.alloc(usize, n);
        for (0..n) |i| {
            parent[i] = i;
            rep_node[i] = i;
            size[i] = 1;
        }
        return .{ .parent = parent, .rep_node = rep_node, .size = size };
    }

    fn deinit(self: *DisjointSet, allocator: std.mem.Allocator) void {
        allocator.free(self.parent);
        allocator.free(self.rep_node);
        allocator.free(self.size);
    }

    fn find(self: *DisjointSet, x_in: usize) usize {
        var x = x_in;
        while (self.parent[x] != x) : (x = self.parent[x]) {}
        var cur = x_in;
        while (self.parent[cur] != x) {
            const nxt = self.parent[cur];
            self.parent[cur] = x;
            cur = nxt;
        }
        return x;
    }
};

pub fn buildGuideTree(
    allocator: std.mem.Allocator,
    seqs: []const []const u8,
    method: Method,
    dist_kind: lcs.DistanceKind,
    n_threads: usize,
) !GuideTree {
    return buildGuideTreeWithIo(allocator, null, seqs, method, dist_kind, n_threads);
}

pub fn buildGuideTreeWithIo(
    allocator: std.mem.Allocator,
    io: ?std.Io,
    seqs: []const []const u8,
    method: Method,
    dist_kind: lcs.DistanceKind,
    n_threads: usize,
) !GuideTree {
    const n = seqs.len;
    if (n <= 1) {
        return .{
            .allocator = allocator,
            .n_seqs = n,
            .merges = try allocator.alloc(MergeNode, 0),
        };
    }
    return switch (method) {
        .sl => buildPrimMst(allocator, io, seqs, dist_kind, n_threads),
        .upgma => buildUpgma(allocator, seqs, dist_kind, n_threads),
    };
}

/// O(N)-memory Prim MST -> single-linkage binary guide tree.
/// Never allocates an N x N matrix. Uses sound length-based lower-bound pruning.
/// When `io` is provided, reuses a persistent `zbiokit-commons.thread.Team` to
/// eliminate per-iteration OS thread spawn overhead.
fn buildPrimMst(
    allocator: std.mem.Allocator,
    io: ?std.Io,
    seqs: []const []const u8,
    dist_kind: lcs.DistanceKind,
    n_threads: usize,
) !GuideTree {
    const n = seqs.len;
    const inf = std.math.inf(f64);

    // Precompute bit-vector profiles only for sequences longer than 64 residues.
    var profiles = try allocator.alloc(?lcs.BitProfile, n);
    defer {
        for (profiles) |*p| {
            if (p.*) |*prof| prof.deinit();
        }
        allocator.free(profiles);
    }
    @memset(profiles, null);
    for (seqs, 0..) |s, i| {
        if (s.len > 64) {
            profiles[i] = try lcs.BitProfile.init(allocator, s);
        }
    }

    // O(N) MST state.
    const best_dist = try allocator.alloc(f64, n);
    defer allocator.free(best_dist);
    const best_parent = try allocator.alloc(usize, n);
    defer allocator.free(best_parent);
    const in_tree = try allocator.alloc(bool, n);
    defer allocator.free(in_tree);
    const active = try allocator.alloc(usize, n);
    defer allocator.free(active);
    const edges = try allocator.alloc(MstEdge, n - 1);
    defer allocator.free(edges);

    @memset(best_dist, inf);
    @memset(best_parent, 0);
    @memset(in_tree, false);

    // Start from the median-length sequence (deterministic seed).
    const root_seq: usize = 0;
    in_tree[root_seq] = true;
    best_dist[root_seq] = 0.0;

    var last_added = root_seq;
    var pruned_total: u64 = 0;
    var computed_total: u64 = 0;

    // Max word count for reusable per-thread scratch buffers.
    var max_words: usize = 1;
    for (seqs) |s| {
        const w = (s.len + 63) / 64;
        if (w > max_words) max_words = w;
    }

    const eff_threads = @max(@as(usize, 1), @min(n_threads, 32));
    var team: ?*commons.thread.Team = null;
    if (io) |io_val| {
        if (eff_threads > 1 and n >= 128) {
            team = commons.thread.Team.init(allocator, io_val, eff_threads) catch null;
        }
    }
    defer if (team) |t| t.deinit();

    const num_workers = if (team) |t| t.count() else 1;
    const scratch_pool = try allocator.alloc([]u64, num_workers);
    defer {
        for (scratch_pool) |buf| allocator.free(buf);
        allocator.free(scratch_pool);
    }
    for (scratch_pool) |*buf| {
        buf.* = try allocator.alloc(u64, max_words);
    }

    const pruned_counts = try allocator.alloc(u64, num_workers);
    defer allocator.free(pruned_counts);
    const computed_counts = try allocator.alloc(u64, num_workers);
    defer allocator.free(computed_counts);

    for (0..n - 1) |step| {
        // Collect vertices not yet in the MST into compact list `active`.
        var n_active: usize = 0;
        for (0..n) |j| {
            if (!in_tree[j]) {
                active[n_active] = j;
                n_active += 1;
            }
        }

        const seq_u = seqs[last_added];
        const prof_u = if (profiles[last_added]) |*p| p else null;

        const Ctx = struct {
            seqs: []const []const u8,
            profiles: []const ?lcs.BitProfile,
            active: []const usize,
            best_dist: []f64,
            best_parent: []usize,
            last_added: usize,
            seq_u: []const u8,
            prof_u: ?*const lcs.BitProfile,
            dist_kind: lcs.DistanceKind,
            scratch_pool: []const []u64,
            pruned_counts: []u64,
            computed_counts: []u64,
            chunk_size: usize,

            fn runRange(ctx: *const @This(), start: usize, end: usize, worker: usize) void {
                const v_buf = ctx.scratch_pool[worker];
                var local_pruned: u64 = 0;
                var local_computed: u64 = 0;
                for (ctx.active[start..end]) |j| {
                    const seq_j = ctx.seqs[j];
                    const cur_best = ctx.best_dist[j];
                    // Mathematically sound pruning: lcs(u, j) <= min(|u|, |j|).
                    const lb = lcs.distanceLowerBound(ctx.dist_kind, ctx.seq_u.len, seq_j.len);
                    if (lb >= cur_best) {
                        local_pruned += 1;
                        continue;
                    }
                    const lcs_len: usize = if (seq_j.len <= 64)
                        lcs.lcsLenU64(ctx.seq_u, seq_j)
                    else if (ctx.seq_u.len <= 64)
                        lcs.lcsLenU64(seq_j, ctx.seq_u)
                    else if (ctx.seq_u.len <= seq_j.len)
                        ctx.prof_u.?.lcsWithScratch(seq_j, v_buf)
                    else
                        ctx.profiles[j].?.lcsWithScratch(ctx.seq_u, v_buf);

                    local_computed += 1;
                    const d = lcs.distanceFromLcs(ctx.dist_kind, ctx.seq_u.len, seq_j.len, lcs_len);
                    if (d < cur_best or (d == cur_best and ctx.last_added < ctx.best_parent[j])) {
                        ctx.best_dist[j] = d;
                        ctx.best_parent[j] = ctx.last_added;
                    }
                }
                ctx.pruned_counts[worker] += local_pruned;
                ctx.computed_counts[worker] += local_computed;
            }

            fn runTask(ctx: *const @This(), worker: usize, task_idx: usize) void {
                const s = task_idx * ctx.chunk_size;
                if (s >= ctx.active.len) return;
                const e = @min(ctx.active.len, s + ctx.chunk_size);
                ctx.runRange(s, e, worker);
            }
        };

        const grain: usize = 32;
        const n_tasks = (n_active + grain - 1) / grain;
        const ctx = Ctx{
            .seqs = seqs,
            .profiles = profiles,
            .active = active[0..n_active],
            .best_dist = best_dist,
            .best_parent = best_parent,
            .last_added = last_added,
            .seq_u = seq_u,
            .prof_u = prof_u,
            .dist_kind = dist_kind,
            .scratch_pool = scratch_pool,
            .pruned_counts = pruned_counts,
            .computed_counts = computed_counts,
            .chunk_size = grain,
        };

        @memset(pruned_counts, 0);
        @memset(computed_counts, 0);
        if (team) |t| {
            if (n_active >= 96) {
                t.run(n_tasks, &ctx, Ctx.runTask);
            } else {
                ctx.runRange(0, n_active, 0);
            }
        } else {
            ctx.runRange(0, n_active, 0);
        }
        for (0..num_workers) |w_idx| {
            pruned_total += pruned_counts[w_idx];
            computed_total += computed_counts[w_idx];
        }

        // Select minimum-weight edge crossing the cut.
        var next_v: usize = active[0];
        var next_d: f64 = best_dist[next_v];
        for (active[1..n_active]) |j| {
            const d = best_dist[j];
            if (d < next_d or (d == next_d and j < next_v)) {
                next_d = d;
                next_v = j;
            }
        }
        in_tree[next_v] = true;
        edges[step] = .{ .u = best_parent[next_v], .v = next_v, .dist = next_d };
        last_added = next_v;
    }

    // Sort MST edges by ascending weight and contract with Union-Find
    // to form the exact single-linkage binary guide tree.
    std.mem.sort(MstEdge, edges, {}, struct {
        fn lessThan(_: void, a: MstEdge, b: MstEdge) bool {
            if (a.dist != b.dist) return a.dist < b.dist;
            if (a.u != b.u) return a.u < b.u;
            return a.v < b.v;
        }
    }.lessThan);

    var dsu = try DisjointSet.init(allocator, n);
    defer dsu.deinit(allocator);
    const merges = try allocator.alloc(MergeNode, n - 1);
    for (edges, 0..) |e, idx| {
        const ra = dsu.find(e.u);
        const rb = dsu.find(e.v);
        std.debug.assert(ra != rb);
        const node_a = dsu.rep_node[ra];
        const node_b = dsu.rep_node[rb];
        const new_size = dsu.size[ra] + dsu.size[rb];
        merges[idx] = .{
            .left = node_a,
            .right = node_b,
            .dist = e.dist,
            .size = new_size,
        };
        const new_node = n + idx;
        if (dsu.size[ra] >= dsu.size[rb]) {
            dsu.parent[rb] = ra;
            dsu.size[ra] = new_size;
            dsu.rep_node[ra] = new_node;
        } else {
            dsu.parent[ra] = rb;
            dsu.size[rb] = new_size;
            dsu.rep_node[rb] = new_node;
        }
    }

    return .{
        .allocator = allocator,
        .n_seqs = n,
        .merges = merges,
        .pruned_pairs = pruned_total,
        .computed_pairs = computed_total,
    };
}

/// Compact upper-triangular UPGMA guide tree (average linkage).
fn buildUpgma(
    allocator: std.mem.Allocator,
    seqs: []const []const u8,
    dist_kind: lcs.DistanceKind,
    n_threads: usize,
) !GuideTree {
    const n = seqs.len;
    const mat_len = n * (n - 1) / 2;
    const dists = try allocator.alloc(f64, mat_len);
    defer allocator.free(dists);

    var profiles = try allocator.alloc(?lcs.BitProfile, n);
    defer {
        for (profiles) |*p| {
            if (p.*) |*prof| prof.deinit();
        }
        allocator.free(profiles);
    }
    @memset(profiles, null);
    for (seqs, 0..) |s, i| {
        if (s.len > 64) {
            profiles[i] = try lcs.BitProfile.init(allocator, s);
        }
    }

    var max_words: usize = 1;
    for (seqs) |s| {
        const w = (s.len + 63) / 64;
        if (w > max_words) max_words = w;
    }

    // Parallel row-wise distance matrix fill using zbiokit-commons thread helper.
    const row_ctx = struct {
        seqs: []const []const u8,
        profiles: []const ?lcs.BitProfile,
        dists: []f64,
        dist_kind: lcs.DistanceKind,
        allocator: std.mem.Allocator,
        max_words: usize,

        fn work(ctx: *const @This(), i: usize) void {
            const v_buf = ctx.allocator.alloc(u64, ctx.max_words) catch return;
            defer ctx.allocator.free(v_buf);
            const si = ctx.seqs[i];
            const base = i * (i - 1) / 2;
            for (0..i) |j| {
                const sj = ctx.seqs[j];
                const lcs_len: usize = if (sj.len <= 64)
                    lcs.lcsLenU64(si, sj)
                else if (si.len <= 64)
                    lcs.lcsLenU64(sj, si)
                else if (si.len <= sj.len)
                    ctx.profiles[i].?.lcsWithScratch(sj, v_buf)
                else
                    ctx.profiles[j].?.lcsWithScratch(si, v_buf);
                ctx.dists[base + j] = lcs.distanceFromLcs(ctx.dist_kind, si.len, sj.len, lcs_len);
            }
        }
    }{
        .seqs = seqs,
        .profiles = profiles,
        .dists = dists,
        .dist_kind = dist_kind,
        .allocator = allocator,
        .max_words = max_words,
    };

    const eff_threads = commons.thread.resolveThreadCount(n_threads, n, 16);
    if (eff_threads <= 1 or n < 32) {
        for (1..n) |i| row_ctx.work(i);
    } else {
        const range_fn = struct {
            fn call(ctx: *const @TypeOf(row_ctx), lo: usize, hi: usize) void {
                for (lo..hi) |idx| ctx.work(idx + 1);
            }
        }.call;
        try commons.thread.parallelForRange(allocator, n - 1, .{ .n_threads = eff_threads }, &row_ctx, range_fn);
    }

    const triIdx = struct {
        inline fn get(a: usize, b: usize) usize {
            return if (a > b) a * (a - 1) / 2 + b else b * (b - 1) / 2 + a;
        }
    }.get;

    // Active cluster tracking.
    const alive = try allocator.alloc(bool, n);
    defer allocator.free(alive);
    const cluster_node = try allocator.alloc(usize, n);
    defer allocator.free(cluster_node);
    const cluster_size = try allocator.alloc(usize, n);
    defer allocator.free(cluster_size);
    @memset(alive, true);
    for (0..n) |i| {
        cluster_node[i] = i;
        cluster_size[i] = 1;
    }

    const merges = try allocator.alloc(MergeNode, n - 1);
    for (0..n - 1) |step| {
        var best_i: usize = 0;
        var best_j: usize = 0;
        var best_d: f64 = std.math.inf(f64);
        for (0..n) |i| {
            if (!alive[i]) continue;
            for (0..i) |j| {
                if (!alive[j]) continue;
                const d = dists[triIdx(i, j)];
                if (d < best_d) {
                    best_d = d;
                    best_i = j;
                    best_j = i;
                }
            }
        }

        const si = cluster_size[best_i];
        const sj = cluster_size[best_j];
        const new_sz = si + sj;
        merges[step] = .{
            .left = cluster_node[best_i],
            .right = cluster_node[best_j],
            .dist = best_d,
            .size = new_sz,
        };

        // Weighted average update into slot `best_i`.
        const fi: f64 = @floatFromInt(si);
        const fj: f64 = @floatFromInt(sj);
        const denom: f64 = @floatFromInt(new_sz);
        for (0..n) |k| {
            if (!alive[k] or k == best_i or k == best_j) continue;
            const di = dists[triIdx(best_i, k)];
            const dj = dists[triIdx(best_j, k)];
            dists[triIdx(best_i, k)] = (di * fi + dj * fj) / denom;
        }
        cluster_node[best_i] = n + step;
        cluster_size[best_i] = new_sz;
        alive[best_j] = false;
    }

    return .{
        .allocator = allocator,
        .n_seqs = n,
        .merges = merges,
        .pruned_pairs = 0,
        .computed_pairs = @intCast(mat_len),
    };
}

test "Prim MST single-linkage and UPGMA produce valid trees" {
    const alloc = std.testing.allocator;
    const seqs = [_][]const u8{
        &[_]u8{ 0, 1, 2, 3, 4, 5 },
        &[_]u8{ 0, 1, 2, 3, 4, 6 },
        &[_]u8{ 10, 11, 12, 13, 14, 15 },
        &[_]u8{ 10, 11, 12, 13, 14, 16 },
    };
    const labels = [_][]const u8{ "A1", "A2", "B1", "B2" };

    var sl = try buildGuideTree(alloc, &seqs, .sl, .indel075, 1);
    defer sl.deinit();
    try std.testing.expectEqual(@as(usize, 3), sl.merges.len);
    try std.testing.expectEqual(@as(usize, 4), sl.merges[2].size);
    // Close pairs must merge before distant clusters.
    try std.testing.expect(sl.merges[0].dist < sl.merges[2].dist);
    try std.testing.expect(sl.merges[1].dist < sl.merges[2].dist);

    var upgma = try buildGuideTree(alloc, &seqs, .upgma, .pdist, 1);
    defer upgma.deinit();
    try std.testing.expectEqual(@as(usize, 3), upgma.merges.len);
    try std.testing.expect(upgma.merges[0].dist < upgma.merges[2].dist);

    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try sl.writeNewick(&aw.writer, &labels);
    try std.testing.expect(aw.written().len > 5);
}
