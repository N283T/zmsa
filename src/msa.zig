//! Sequence and MSA I/O built on `zbiokit-commons` (`io/seq.zig`, `io/compress.zig`).
//!
//! Transparently reads FASTA, A3M, and Stockholm alignments with optional
//! `.gz`, `.zst`, or `.lz4` compression detected via magic bytes.

const std = @import("std");
const commons = @import("zbiokit_commons");
const alpha = @import("alphabet.zig");

pub const max_input_bytes: usize = 512 * 1024 * 1024; // 512 MiB

pub const Format = enum {
    fasta,
    a3m,
    stockholm,

    pub fn parse(s: []const u8) ?Format {
        if (std.ascii.eqlIgnoreCase(s, "fasta") or std.ascii.eqlIgnoreCase(s, "fa") or std.ascii.eqlIgnoreCase(s, "afa")) return .fasta;
        if (std.ascii.eqlIgnoreCase(s, "a3m")) return .a3m;
        if (std.ascii.eqlIgnoreCase(s, "stockholm") or std.ascii.eqlIgnoreCase(s, "sto") or std.ascii.eqlIgnoreCase(s, "stk")) return .stockholm;
        return null;
    }

    pub fn fromPath(path: []const u8) ?Format {
        const base = commons.io.compress.stripExtension(path);
        if (std.ascii.endsWithIgnoreCase(base, ".sto") or std.ascii.endsWithIgnoreCase(base, ".stk") or std.ascii.endsWithIgnoreCase(base, ".stockholm")) {
            return .stockholm;
        }
        if (std.ascii.endsWithIgnoreCase(base, ".a3m")) {
            return .a3m;
        }
        if (std.ascii.endsWithIgnoreCase(base, ".fa") or std.ascii.endsWithIgnoreCase(base, ".faa") or std.ascii.endsWithIgnoreCase(base, ".fasta") or std.ascii.endsWithIgnoreCase(base, ".afa")) {
            return .fasta;
        }
        return null;
    }
};

pub const SeqRecord = struct {
    id: []u8,
    description: []u8,
    /// ASCII sequence bytes (uppercase for aligned sequences, gaps preserved if `keep_gaps`).
    seq: []u8,
    /// Encoded alphabet indices `[0..24]` (`24` = gap).
    encoded: []u8,
};

pub const SeqSet = struct {
    allocator: std.mem.Allocator,
    records: []SeqRecord,
    format: Format,

    pub fn deinit(self: *SeqSet) void {
        for (self.records) |r| {
            self.allocator.free(r.id);
            self.allocator.free(r.description);
            self.allocator.free(r.seq);
            self.allocator.free(r.encoded);
        }
        self.allocator.free(self.records);
        self.* = undefined;
    }

    pub fn isAligned(self: *const SeqSet) bool {
        if (self.records.len == 0) return true;
        const n = self.records[0].seq.len;
        for (self.records[1..]) |r| {
            if (r.seq.len != n) return false;
        }
        return true;
    }

    pub fn alignmentWidth(self: *const SeqSet) usize {
        if (self.records.len == 0) return 0;
        return self.records[0].seq.len;
    }
};

fn detectFormat(data: []const u8, path: []const u8) Format {
    if (std.mem.startsWith(u8, std.mem.trimStart(u8, data, " \t\r\n"), "# STOCKHOLM")) {
        return .stockholm;
    }
    if (Format.fromPath(path)) |fmt| return fmt;
    return .fasta;
}

/// Load a sequence set or MSA from disk, auto-detecting compression and format.
/// When `strip_gaps` is true, gap characters (`-`, `.`) and lowercase A3M inserts
/// are normalized so unaligned input can be fed directly into `zmsa align`.
pub fn loadFile(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    strip_gaps: bool,
) !SeqSet {
    const raw = try commons.io.compress.readFileMaybeCompressed(allocator, io, path, max_input_bytes);
    defer allocator.free(raw);
    return parseBytes(allocator, raw, path, strip_gaps);
}

pub fn parseBytes(
    allocator: std.mem.Allocator,
    data: []const u8,
    path_hint: []const u8,
    strip_gaps: bool,
) !SeqSet {
    const fmt = detectFormat(data, path_hint);
    var records: std.ArrayList(SeqRecord) = .empty;
    errdefer {
        for (records.items) |r| {
            allocator.free(r.id);
            allocator.free(r.description);
            allocator.free(r.seq);
            allocator.free(r.encoded);
        }
        records.deinit(allocator);
    }

    switch (fmt) {
        .stockholm => {
            var aln = try commons.io.seq.stockholm.parseFirst(allocator, data);
            defer aln.deinit();
            for (aln.sequences) |s| {
                const clean = try normalizeSeq(allocator, s.seq, strip_gaps, false);
                errdefer allocator.free(clean);
                const enc = try alpha.encodeSequence(allocator, clean, strip_gaps);
                errdefer allocator.free(enc);
                try records.append(allocator, .{
                    .id = try allocator.dupe(u8, s.name),
                    .description = try allocator.dupe(u8, ""),
                    .seq = clean,
                    .encoded = enc,
                });
            }
        },
        .a3m => {
            var fit = commons.io.seq.fasta.Iterator.init(data);
            while (try fit.next(allocator)) |rec_val| {
                var rec = rec_val;
                defer rec.deinit(allocator);
                const stripped = try commons.io.seq.a3m.stripInserts(allocator, rec.seq);
                defer allocator.free(stripped);
                const clean = try normalizeSeq(allocator, stripped, strip_gaps, false);
                errdefer allocator.free(clean);
                const enc = try alpha.encodeSequence(allocator, clean, strip_gaps);
                errdefer allocator.free(enc);
                try records.append(allocator, .{
                    .id = try allocator.dupe(u8, rec.id),
                    .description = try allocator.dupe(u8, rec.description),
                    .seq = clean,
                    .encoded = enc,
                });
            }
        },
        .fasta => {
            var fit = commons.io.seq.fasta.Iterator.init(data);
            while (try fit.next(allocator)) |rec_val| {
                var rec = rec_val;
                defer rec.deinit(allocator);
                const clean = try normalizeSeq(allocator, rec.seq, strip_gaps, true);
                errdefer allocator.free(clean);
                const enc = try alpha.encodeSequence(allocator, clean, strip_gaps);
                errdefer allocator.free(enc);
                try records.append(allocator, .{
                    .id = try allocator.dupe(u8, rec.id),
                    .description = try allocator.dupe(u8, rec.description),
                    .seq = clean,
                    .encoded = enc,
                });
            }
        },
    }

    return .{
        .allocator = allocator,
        .records = try records.toOwnedSlice(allocator),
        .format = fmt,
    };
}

fn normalizeSeq(allocator: std.mem.Allocator, raw: []const u8, strip_gaps: bool, upper: bool) ![]u8 {
    var out: std.ArrayList(u8) = .empty;
    errdefer out.deinit(allocator);
    try out.ensureTotalCapacity(allocator, raw.len);
    for (raw) |c| {
        if (c == ' ' or c == '\t' or c == '\r' or c == '\n') continue;
        if (strip_gaps and alpha.isGapChar(c)) continue;
        if (c == '.') {
            try out.append(allocator, '-');
        } else if (upper) {
            try out.append(allocator, std.ascii.toUpper(c));
        } else {
            try out.append(allocator, c);
        }
    }
    return out.toOwnedSlice(allocator);
}

/// Write an alignment (or sequence set) in FASTA, A3M, or Stockholm format.
pub fn writeAlignment(
    w: *std.Io.Writer,
    format: Format,
    ids: []const []const u8,
    descriptions: ?[]const []const u8,
    seqs: []const []const u8,
    wrap_width: usize,
) !void {
    switch (format) {
        .fasta, .a3m => {
            for (ids, seqs, 0..) |id, seq, i| {
                const desc = if (descriptions) |ds| ds[i] else "";
                try commons.io.seq.fasta.writeRecord(w, id, desc, seq, wrap_width);
            }
        },
        .stockholm => {
            try w.writeAll("# STOCKHOLM 1.0\n");
            var max_id: usize = 0;
            for (ids) |id| {
                if (id.len > max_id) max_id = id.len;
            }
            const pad_to = max_id + 2;
            for (ids, seqs) |id, seq| {
                try w.writeAll(id);
                var p: usize = id.len;
                while (p < pad_to) : (p += 1) try w.writeByte(' ');
                try w.writeAll(seq);
                try w.writeByte('\n');
            }
            try w.writeAll("//\n");
        },
    }
}

/// Write formatted output to a file path, or stdout when `path` is null or "-".
pub fn writeOutputFile(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: ?[]const u8,
    bytes: []const u8,
) !void {
    const out_path = path orelse "-";
    if (std.mem.eql(u8, out_path, "-")) {
        var buf: [64 * 1024]u8 = undefined;
        var sw = std.Io.File.stdout().writer(io, &buf);
        try sw.interface.writeAll(bytes);
        try sw.interface.flush();
        return;
    }
    const maybe_gz = if (commons.io.compress.gzip.hasExtension(out_path))
        try commons.io.compress.gzip.compressSlice(allocator, bytes, .default)
    else
        null;
    defer if (maybe_gz) |g| allocator.free(g);

    const payload = maybe_gz orelse bytes;
    const file = try std.Io.Dir.cwd().createFile(io, out_path, .{});
    defer file.close(io);
    var buf: [64 * 1024]u8 = undefined;
    var fw = file.writerStreaming(io, &buf);
    try fw.interface.writeAll(payload);
    try fw.interface.flush();
}

test "parse FASTA, A3M, Stockholm and strip gaps" {
    const alloc = std.testing.allocator;
    const fa = ">s1 first\nac-DE\n>s2\nACD-E\n";
    var s1 = try parseBytes(alloc, fa, "test.fasta", true);
    defer s1.deinit();
    try std.testing.expectEqual(@as(usize, 2), s1.records.len);
    try std.testing.expectEqualStrings("ACDE", s1.records[0].seq);
    try std.testing.expectEqualStrings("ACDE", s1.records[1].seq);

    const a3m_src = ">q\nMKTLL\n>h1\nMKabT-L\n";
    var s2 = try parseBytes(alloc, a3m_src, "test.a3m", false);
    defer s2.deinit();
    try std.testing.expect(s2.isAligned());
    try std.testing.expectEqualStrings("MKT-L", s2.records[1].seq);

    const sto = "# STOCKHOLM 1.0\ns1 AC-GT\ns2 ACGGT\n//\n";
    var s3 = try parseBytes(alloc, sto, "test.sto", false);
    defer s3.deinit();
    try std.testing.expect(s3.isAligned());
    try std.testing.expectEqual(@as(usize, 5), s3.alignmentWidth());
}
