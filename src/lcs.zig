//! Bit-parallel Allison-Dix / Hyyro Longest Common Subsequence (LCS) engine.
//!
//! Provides:
//! - Single-word `u64` fast path for target sequences of length <= 64.
//! - Multi-word `[]u64` arbitrary-length bit-parallel LCS with carry/borrow propagation.
//! - SIMD-batched (`@Vector(LANES, u64)`) multi-target bit-parallel LCS against one query.
//! - Exact length-based lower-bound distance pruning matching `proofs/LcsAndTreeSoundness.lean`.

const std = @import("std");
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");

pub const ALPHA_SIZE = alpha.ALPHA_SIZE;

pub const DistanceKind = enum {
    indel075,
    indel,
    pdist,

    pub fn parse(s: []const u8) ?DistanceKind {
        if (std.ascii.eqlIgnoreCase(s, "indel075") or std.ascii.eqlIgnoreCase(s, "indel075_div_lcs")) return .indel075;
        if (std.ascii.eqlIgnoreCase(s, "indel") or std.ascii.eqlIgnoreCase(s, "indel_div_lcs")) return .indel;
        if (std.ascii.eqlIgnoreCase(s, "pdist") or std.ascii.eqlIgnoreCase(s, "p_dist")) return .pdist;
        return null;
    }

    pub fn name(self: DistanceKind) []const u8 {
        return switch (self) {
            .indel075 => "indel075_div_lcs",
            .indel => "indel_div_lcs",
            .pdist => "p_dist",
        };
    }
};

/// Upper bound on LCS length used for mathematically sound neighbor pruning:
/// `lcs(a, b) <= min(|a|, |b|)` (formally verified in `proofs/LcsAndTreeSoundness.lean`).
pub inline fn lcsUpperBound(len_a: usize, len_b: usize) usize {
    return @min(len_a, len_b);
}

/// Exact distance from sequence lengths and LCS length.
pub inline fn distanceFromLcs(kind: DistanceKind, len_a: usize, len_b: usize, lcs_len: usize) f64 {
    if (len_a == 0 and len_b == 0) return 0.0;
    if (lcs_len == 0) return switch (kind) {
        .pdist => 1.0,
        .indel, .indel075 => @as(f64, @floatFromInt(len_a + len_b + 1)),
    };
    const la: f64 = @floatFromInt(len_a);
    const lb: f64 = @floatFromInt(len_b);
    const k: f64 = @floatFromInt(lcs_len);
    return switch (kind) {
        .indel075 => (la + lb - 2.0 * k) / std.math.pow(f64, k, 0.75),
        .indel => (la + lb - 2.0 * k) / k,
        .pdist => 1.0 - (k / @max(la, lb)),
    };
}

/// Sound lower bound on `distanceFromLcs(kind, len_a, len_b, lcs(a, b))`
/// derived solely from sequence lengths via `lcs(a, b) <= min(len_a, len_b)`.
/// Whenever `distanceLowerBound(kind, len_a, len_b) >= best_dist`, exact LCS
/// cannot produce a strictly smaller distance.
pub inline fn distanceLowerBound(kind: DistanceKind, len_a: usize, len_b: usize) f64 {
    return distanceFromLcs(kind, len_a, len_b, lcsUpperBound(len_a, len_b));
}

/// Single-word bit-parallel LCS when `b.len <= 64`.
/// Caller guarantees `b.len <= 64` and elements are encoded in `[0, ALPHA_SIZE)`.
pub fn lcsLenU64(a: []const u8, b: []const u8) usize {
    if (a.len == 0 or b.len == 0) return 0;
    std.debug.assert(b.len <= 64);

    var peq: [ALPHA_SIZE]u64 = @splat(0);
    for (b, 0..) |c, j| {
        if (c < ALPHA_SIZE) {
            peq[c] |= @as(u64, 1) << @intCast(j);
        }
    }

    var v: u64 = 0;
    for (a) |c| {
        if (c >= ALPHA_SIZE) continue;
        const x = peq[c] | v;
        const sub = (v << 1) | 1;
        const t = x -% sub;
        v = x & ~t;
    }

    const mask: u64 = if (b.len == 64) ~@as(u64, 0) else (@as(u64, 1) << @intCast(b.len)) - 1;
    return @popCount(v & mask);
}

/// Precomputed bit-vector pattern table (`peq`) for a single sequence `query`.
/// Layout is `[ALPHA_SIZE][n_words]u64` for cache-friendly streaming across targets.
pub const BitProfile = struct {
    allocator: std.mem.Allocator,
    len: usize,
    n_words: usize,
    peq: []u64, // size ALPHA_SIZE * n_words

    pub fn init(allocator: std.mem.Allocator, seq: []const u8) !BitProfile {
        const n_words = (seq.len + 63) / 64;
        const peq = try allocator.alloc(u64, ALPHA_SIZE * n_words);
        @memset(peq, 0);
        for (seq, 0..) |c, j| {
            if (c < ALPHA_SIZE) {
                const w = j >> 6;
                const bit: u6 = @intCast(j & 63);
                peq[@as(usize, c) * n_words + w] |= @as(u64, 1) << bit;
            }
        }
        return .{
            .allocator = allocator,
            .len = seq.len,
            .n_words = n_words,
            .peq = peq,
        };
    }

    pub fn deinit(self: *BitProfile) void {
        self.allocator.free(self.peq);
        self.* = undefined;
    }

    /// Exact multi-word bit-parallel LCS length against `other`.
    /// Reuses caller-supplied `v_buf` (must have length >= `self.n_words`).
    pub fn lcsWithScratch(self: *const BitProfile, other: []const u8, v_buf: []u64) usize {
        if (self.len == 0 or other.len == 0) return 0;
        const nw = self.n_words;
        std.debug.assert(v_buf.len >= nw);
        const v = v_buf[0..nw];
        @memset(v, 0);

        if (nw == 1) {
            var vw: u64 = 0;
            for (other) |c| {
                if (c >= ALPHA_SIZE) continue;
                const x = self.peq[@as(usize, c)] | vw;
                const sub = (vw << 1) | 1;
                const t = x -% sub;
                vw = x & ~t;
            }
            const rem: u6 = @intCast(self.len & 63);
            const mask: u64 = if (rem == 0) ~@as(u64, 0) else (@as(u64, 1) << rem) - 1;
            return @popCount(vw & mask);
        }

        for (other) |c| {
            if (c >= ALPHA_SIZE) continue;
            const row = self.peq[@as(usize, c) * nw ..][0..nw];
            var shift_carry: u64 = 1;
            var borrow: u64 = 0;
            for (0..nw) |w| {
                const vw = v[w];
                const x = row[w] | vw;
                const sub = (vw << 1) | shift_carry;
                shift_carry = vw >> 63;

                const d1 = @subWithOverflow(x, sub);
                const d2 = @subWithOverflow(d1[0], borrow);
                borrow = @intFromBool(d1[1] != 0 or d2[1] != 0);
                v[w] = x & ~d2[0];
            }
        }

        var count: usize = 0;
        for (0..nw - 1) |w| {
            count += @popCount(v[w]);
        }
        const rem: u6 = @intCast(self.len & 63);
        const last_mask: u64 = if (rem == 0) ~@as(u64, 0) else (@as(u64, 1) << rem) - 1;
        count += @popCount(v[nw - 1] & last_mask);
        return count;
    }

    /// SIMD-batched exact bit-parallel LCS comparing `LANES` target sequences
    /// simultaneously against `self`.
    /// Uses cross-architecture `@Vector(LANES, u64)` (maps cleanly to NEON on ARM64
    /// and AVX2/SSE2 on x86_64).
    pub fn lcsBatchWithScratch(
        self: *const BitProfile,
        comptime LANES: usize,
        targets: [LANES][]const u8,
        v_buf: []@Vector(LANES, u64),
    ) [LANES]usize {
        var res: [LANES]usize = @splat(0);
        if (self.len == 0) return res;

        const Vec = @Vector(LANES, u64);
        const nw = self.n_words;
        std.debug.assert(v_buf.len >= nw);
        const v = v_buf[0..nw];
        const zero: Vec = @splat(0);
        const ones: Vec = @splat(1);
        const shift63: @Vector(LANES, u6) = @splat(63);
        const shift1: @Vector(LANES, u6) = @splat(1);
        @memset(v, zero);

        var max_len: usize = 0;
        inline for (0..LANES) |l| {
            if (targets[l].len > max_len) max_len = targets[l].len;
        }
        if (max_len == 0) return res;

        for (0..max_len) |i| {
            var c_arr: [LANES]u8 = undefined;
            var active_arr: [LANES]u64 = undefined;
            inline for (0..LANES) |l| {
                if (i < targets[l].len and targets[l][i] < ALPHA_SIZE) {
                    c_arr[l] = targets[l][i];
                    active_arr[l] = ~@as(u64, 0);
                } else {
                    c_arr[l] = 0;
                    active_arr[l] = 0;
                }
            }
            const active_mask: Vec = active_arr;

            var shift_carry: Vec = ones;
            var borrow: Vec = zero;
            for (0..nw) |w| {
                var m_arr: [LANES]u64 = undefined;
                inline for (0..LANES) |l| {
                    m_arr[l] = self.peq[@as(usize, c_arr[l]) * nw + w];
                }
                const m_vec: Vec = m_arr & active_mask;
                const vw = v[w];
                const x = m_vec | vw;
                const sub = (vw << shift1) | shift_carry;
                shift_carry = vw >> shift63;

                const d1 = x -% sub;
                const b1 = commons.simd.boolMaskToInt(LANES, x < sub);
                const d2 = d1 -% borrow;
                const b2 = commons.simd.boolMaskToInt(LANES, d1 < borrow);
                const br_bits = b1 | b2;
                var br_arr: [LANES]u64 = undefined;
                inline for (0..LANES) |l| {
                    br_arr[l] = @intFromBool(((br_bits >> @intCast(l)) & 1) != 0);
                }
                borrow = br_arr;

                const next_v = x & ~d2;
                // Keep inactive lanes unchanged once their target ends.
                v[w] = (next_v & active_mask) | (vw & ~active_mask);
            }
        }

        const rem: u6 = @intCast(self.len & 63);
        const last_mask: u64 = if (rem == 0) ~@as(u64, 0) else (@as(u64, 1) << rem) - 1;
        for (0..nw) |w| {
            const arr: [LANES]u64 = v[w];
            const mask: u64 = if (w == nw - 1) last_mask else ~@as(u64, 0);
            inline for (0..LANES) |l| {
                res[l] += @popCount(arr[l] & mask);
            }
        }
        return res;
    }
};

/// Exact LCS length between two encoded sequences, picking the shorter one for
/// the bit-vector profile to minimize word count.
pub fn lcsLen(allocator: std.mem.Allocator, a: []const u8, b: []const u8) !usize {
    if (a.len == 0 or b.len == 0) return 0;
    const short, const long = if (b.len <= a.len) .{ b, a } else .{ a, b };
    if (short.len <= 64) return lcsLenU64(long, short);

    var prof = try BitProfile.init(allocator, short);
    defer prof.deinit();
    const v_buf = try allocator.alloc(u64, prof.n_words);
    defer allocator.free(v_buf);
    return prof.lcsWithScratch(long, v_buf);
}

/// Reference quadratic DP LCS (used for unit-test oracle verification).
pub fn lcsLenNaive(allocator: std.mem.Allocator, a: []const u8, b: []const u8) !usize {
    if (a.len == 0 or b.len == 0) return 0;
    var prev = try allocator.alloc(usize, b.len + 1);
    defer allocator.free(prev);
    var curr = try allocator.alloc(usize, b.len + 1);
    defer allocator.free(curr);
    @memset(prev, 0);
    for (a) |ca| {
        curr[0] = 0;
        for (b, 0..) |cb, j| {
            curr[j + 1] = if (ca == cb) prev[j] + 1 else @max(prev[j + 1], curr[j]);
        }
        std.mem.swap([]usize, &prev, &curr);
    }
    return prev[b.len];
}

test "bit-parallel u64, multi-word, and SIMD-batched LCS match naive DP" {
    const alloc = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(0x5A4D5341);
    const rng = prng.random();

    const lengths = [_]usize{ 0, 1, 2, 17, 63, 64, 65, 127, 128, 129, 200 };
    for (lengths) |la| {
        const a = try alloc.alloc(u8, la);
        defer alloc.free(a);
        for (a) |*x| x.* = rng.intRangeLessThan(u8, 0, 20);

        for (lengths) |lb| {
            const b = try alloc.alloc(u8, lb);
            defer alloc.free(b);
            for (b) |*x| x.* = rng.intRangeLessThan(u8, 0, 20);

            const expected = try lcsLenNaive(alloc, a, b);
            const got = try lcsLen(alloc, a, b);
            try std.testing.expectEqual(expected, got);
            try std.testing.expect(got <= lcsUpperBound(la, lb));

            // Lower bound soundness check across all distance kinds.
            inline for (.{ DistanceKind.indel075, DistanceKind.indel, DistanceKind.pdist }) |dk| {
                const exact_d = distanceFromLcs(dk, la, lb, got);
                const lb_d = distanceLowerBound(dk, la, lb);
                try std.testing.expect(lb_d <= exact_d + 1e-12);
            }
        }
    }

    // SIMD 4-lane batch check against multi-word profile.
    const q = try alloc.alloc(u8, 137);
    defer alloc.free(q);
    for (q) |*x| x.* = rng.intRangeLessThan(u8, 0, 12);

    var prof = try BitProfile.init(alloc, q);
    defer prof.deinit();

    var targets_mem: [4][]u8 = undefined;
    var targets: [4][]const u8 = undefined;
    const t_lens = [_]usize{ 0, 50, 128, 190 };
    for (0..4) |i| {
        targets_mem[i] = try alloc.alloc(u8, t_lens[i]);
        for (targets_mem[i]) |*x| x.* = rng.intRangeLessThan(u8, 0, 12);
        targets[i] = targets_mem[i];
    }
    defer for (0..4) |i| alloc.free(targets_mem[i]);

    const v_buf = try alloc.alloc(@Vector(4, u64), prof.n_words);
    defer alloc.free(v_buf);
    const batch = prof.lcsBatchWithScratch(4, targets, v_buf);
    for (0..4) |i| {
        const expected = try lcsLenNaive(alloc, q, targets[i]);
        try std.testing.expectEqual(expected, batch[i]);
    }
}
