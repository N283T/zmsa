const std = @import("std");
const build_options = @import("build_options");
const zmsa = @import("zmsa");

const usage_text =
    \\zmsa {s} — FAMSA-2-style Multiple Sequence Alignment & Trimming Engine
    \\
    \\USAGE:
    \\  zmsa align <input.fasta[.gz|.zst]> [OPTIONS]
    \\  zmsa trim  <msa.fasta|a3m|sto[.gz|.zst]> [OPTIONS]
    \\  zmsa stats <msa.fasta|a3m|sto[.gz|.zst]> [OPTIONS]
    \\
    \\ALIGN OPTIONS:
    \\  -i, --input PATH          Input sequences (FASTA/A3M/Stockholm, optional .gz/.zst)
    \\  -o, --out PATH            Output alignment path (default: stdout; .gz auto-compresses)
    \\      --format FMT          Output format: fasta (default) | a3m | stockholm
    \\      --matrix NAME         Scoring matrix: miqs (default) | blosum62 | pfasum43
    \\      --tree METHOD         Guide tree: sl (default, Prim MST O(N) mem) | upgma
    \\      --dist KIND           LCS distance: indel075 (default) | indel | pdist
    \\      --gap-open F          Internal gap open penalty (default: matrix-dependent)
    \\      --gap-ext F           Internal gap extend penalty (default: matrix-dependent)
    \\      --term-gap-open F     Terminal gap open penalty
    \\      --term-gap-ext F      Terminal gap extend penalty
    \\      --refine N|auto|off   Iterative refinement steps (default: auto, 50 steps when N<=1000)
    \\      --no-weights          Use uniform sequence weights instead of guide-tree weights
    \\      --keep-duplicates     Do not deduplicate identical sequences before alignment
    \\      --tree-out PATH       Export guide tree in Newick format
    \\      --wrap N              FASTA line wrap width (default: 0 = unwrapped)
    \\  -t, --threads N           Worker threads (default: 0 = auto)
    \\      --json                Print alignment summary JSON to stderr
    \\
    \\TRIM OPTIONS:
    \\  -i, --input PATH          Input alignment (FASTA/A3M/Stockholm, optional .gz/.zst)
    \\  -o, --out PATH            Output trimmed alignment (default: stdout; .gz auto-compresses)
    \\      --format FMT          Output format: fasta (default) | a3m | stockholm
    \\  -gt, --gt F               Minimum non-gap residue fraction per column [0..1] (default: 0)
    \\  -st, --st F               Minimum normalized similarity threshold [0..1] (default: 0)
    \\  -cons, --cons F           Minimum percentage of columns to retain [0..100] (default: 0)
    \\      --matrix NAME         Matrix for similarity score: blosum62 (default) | miqs | pfasum43
    \\      --keep-query          Never drop columns where the first sequence has a residue
    \\      --wrap N              FASTA line wrap width (default: 0 = unwrapped)
    \\      --json                Print trimming summary JSON to stderr
    \\
    \\STATS OPTIONS:
    \\  -i, --input PATH          Input alignment (FASTA/A3M/Stockholm, optional .gz/.zst)
    \\      --neff-thr F          Identity threshold for Neff calculation (default: 0.80)
    \\      --json                Emit machine-readable JSON to stdout
    \\
    \\GENERAL:
    \\  -h, --help                Show help
    \\  -V, --version             Show version
    \\
;

fn fail(comptime fmt: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ fmt ++ "\n", args);
    std.process.exit(2);
}

fn nextArg(args: []const []const u8, idx: *usize, flag: []const u8) []const u8 {
    idx.* += 1;
    if (idx.* >= args.len) fail("{s} requires a value", .{flag});
    return args[idx.*];
}

fn parseFloat(flag: []const u8, s: []const u8) f64 {
    return std.fmt.parseFloat(f64, s) catch fail("invalid float for {s}: {s}", .{ flag, s });
}

fn parseUsize(flag: []const u8, s: []const u8) usize {
    return std.fmt.parseInt(usize, s, 10) catch fail("invalid integer for {s}: {s}", .{ flag, s });
}

fn writeStdout(io: std.Io, bytes: []const u8) !void {
    var buf: [16 * 1024]u8 = undefined;
    var w = std.Io.File.stdout().writer(io, &buf);
    try w.interface.writeAll(bytes);
    try w.interface.flush();
}

pub fn main(init: std.process.Init) !void {
    const alloc = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        std.process.exit(2);
    }

    const cmd = args[1];
    if (std.mem.eql(u8, cmd, "-h") or std.mem.eql(u8, cmd, "--help")) {
        std.debug.print(usage_text, .{build_options.version});
        return;
    }
    if (std.mem.eql(u8, cmd, "-V") or std.mem.eql(u8, cmd, "--version")) {
        var buf: [64]u8 = undefined;
        try writeStdout(io, std.fmt.bufPrint(&buf, "zmsa {s}\n", .{build_options.version}) catch unreachable);
        return;
    }

    if (std.mem.eql(u8, cmd, "align")) {
        try cmdAlign(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "trim")) {
        try cmdTrim(alloc, io, args[2..]);
    } else if (std.mem.eql(u8, cmd, "stats")) {
        try cmdStats(alloc, io, args[2..]);
    } else {
        fail("unknown command: {s}\nRun 'zmsa --help' for usage.", .{cmd});
    }
}

fn cmdAlign(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var tree_out_path: ?[]const u8 = null;
    var out_fmt: zmsa.msa.Format = .fasta;
    var wrap_width: usize = 0;
    var json_summary = false;

    var opts: zmsa.@"align".AlignOptions = .{ .io = io };
    var custom_gap = false;
    var gaps = zmsa.profile.GapParams.forMatrix(opts.matrix);

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--format")) {
            const s = nextArg(args, &i, a);
            out_fmt = zmsa.msa.Format.parse(s) orelse fail("unknown format: {s}", .{s});
        } else if (std.mem.eql(u8, a, "--matrix")) {
            const s = nextArg(args, &i, a);
            opts.matrix = zmsa.alphabet.MatrixKind.parse(s) orelse fail("unknown matrix: {s}", .{s});
            if (!custom_gap) gaps = zmsa.profile.GapParams.forMatrix(opts.matrix);
        } else if (std.mem.eql(u8, a, "--tree")) {
            const s = nextArg(args, &i, a);
            opts.tree_method = zmsa.tree.Method.parse(s) orelse fail("unknown tree method: {s}", .{s});
        } else if (std.mem.eql(u8, a, "--dist")) {
            const s = nextArg(args, &i, a);
            opts.dist_kind = zmsa.lcs.DistanceKind.parse(s) orelse fail("unknown distance kind: {s}", .{s});
        } else if (std.mem.eql(u8, a, "--gap-open")) {
            gaps.gap_open = @floatCast(parseFloat(a, nextArg(args, &i, a)));
            custom_gap = true;
        } else if (std.mem.eql(u8, a, "--gap-ext")) {
            gaps.gap_ext = @floatCast(parseFloat(a, nextArg(args, &i, a)));
            custom_gap = true;
        } else if (std.mem.eql(u8, a, "--term-gap-open")) {
            gaps.term_gap_open = @floatCast(parseFloat(a, nextArg(args, &i, a)));
            custom_gap = true;
        } else if (std.mem.eql(u8, a, "--term-gap-ext")) {
            gaps.term_gap_ext = @floatCast(parseFloat(a, nextArg(args, &i, a)));
            custom_gap = true;
        } else if (std.mem.eql(u8, a, "--refine")) {
            const s = nextArg(args, &i, a);
            if (zmsa.@"align".RefinementMode.parse(s)) |rm| {
                opts.refine_mode = rm;
                if (rm == .off) opts.n_refinements = 0;
            } else {
                opts.refine_mode = .on;
                opts.n_refinements = parseUsize(a, s);
            }
        } else if (std.mem.eql(u8, a, "--no-weights")) {
            opts.use_weights = false;
        } else if (std.mem.eql(u8, a, "--keep-duplicates")) {
            opts.keep_duplicates = true;
        } else if (std.mem.eql(u8, a, "--tree-out")) {
            tree_out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--wrap")) {
            wrap_width = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            opts.n_threads = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--json")) {
            json_summary = true;
        } else if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else if (a.len > 0 and a[0] != '-') {
            input_path = a;
        } else {
            fail("unknown flag for align: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("align requires an input file", .{});
    if (custom_gap) opts.gap_params = gaps;

    var seqs = try zmsa.msa.loadFile(alloc, io, in_path, true);
    defer seqs.deinit();

    const enc_list = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(enc_list);
    const ids = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(ids);
    const descs = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(descs);
    for (seqs.records, 0..) |r, idx| {
        enc_list[idx] = r.encoded;
        ids[idx] = r.id;
        descs[idx] = r.description;
    }

    var res = try zmsa.@"align".alignSequences(alloc, enc_list, opts);
    defer res.deinit();

    if (tree_out_path) |tp| {
        var tw: std.Io.Writer.Allocating = .init(alloc);
        defer tw.deinit();
        const u_labels = try alloc.alloc([]const u8, res.guide_tree.n_seqs);
        defer alloc.free(u_labels);
        for (0..res.guide_tree.n_seqs) |idx| {
            u_labels[idx] = if (idx < ids.len) ids[idx] else "seq";
        }
        try res.guide_tree.writeNewick(&tw.writer, u_labels);
        try zmsa.msa.writeOutputFile(alloc, io, tp, tw.written());
    }

    const res_seqs: []const []const u8 = @ptrCast(res.seqs);
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try zmsa.msa.writeAlignment(&aw.writer, out_fmt, ids, descs, res_seqs, wrap_width);
    try zmsa.msa.writeOutputFile(alloc, io, out_path, aw.written());

    if (json_summary) {
        std.debug.print(
            "{{\"n_seqs\":{d},\"n_unique\":{d},\"width\":{d},\"matrix\":\"{s}\",\"tree\":\"{s}\",\"dist\":\"{s}\",\"computed_pairs\":{d},\"pruned_pairs\":{d},\"refinements_run\":{d},\"refinements_accepted\":{d},\"sp_before\":{d:.2},\"sp_after\":{d:.2}}}\n",
            .{
                seqs.records.len,
                res.n_unique,
                res.width,
                opts.matrix.name(),
                opts.tree_method.name(),
                opts.dist_kind.name(),
                res.guide_tree.computed_pairs,
                res.guide_tree.pruned_pairs,
                res.refinements_run,
                res.refinements_accepted,
                res.sp_score_before_refine,
                res.sp_score_after_refine,
            },
        );
    }
}

fn cmdTrim(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var out_path: ?[]const u8 = null;
    var out_fmt: zmsa.msa.Format = .fasta;
    var wrap_width: usize = 0;
    var json_summary = false;
    var opts: zmsa.trim.TrimOptions = .{};

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--format")) {
            const s = nextArg(args, &i, a);
            out_fmt = zmsa.msa.Format.parse(s) orelse fail("unknown format: {s}", .{s});
        } else if (std.mem.eql(u8, a, "-gt") or std.mem.eql(u8, a, "--gt")) {
            opts.gt = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "-st") or std.mem.eql(u8, a, "--st")) {
            opts.st = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "-cons") or std.mem.eql(u8, a, "--cons")) {
            opts.cons = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--matrix")) {
            const s = nextArg(args, &i, a);
            opts.matrix = zmsa.alphabet.MatrixKind.parse(s) orelse fail("unknown matrix: {s}", .{s});
        } else if (std.mem.eql(u8, a, "--keep-query")) {
            opts.keep_query = true;
        } else if (std.mem.eql(u8, a, "--wrap")) {
            wrap_width = parseUsize(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--json")) {
            json_summary = true;
        } else if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else if (a.len > 0 and a[0] != '-') {
            input_path = a;
        } else {
            fail("unknown flag for trim: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("trim requires an input alignment", .{});
    var seqs = try zmsa.msa.loadFile(alloc, io, in_path, false);
    defer seqs.deinit();
    if (!seqs.isAligned()) fail("input sequences do not have equal lengths (not aligned)", .{});

    const enc_list = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(enc_list);
    const ids = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(ids);
    const descs = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(descs);
    for (seqs.records, 0..) |r, idx| {
        enc_list[idx] = r.encoded;
        ids[idx] = r.id;
        descs[idx] = r.description;
    }

    var res = try zmsa.trim.trimAlignment(alloc, enc_list, opts);
    defer res.deinit();

    const out_rows: []const []const u8 = @ptrCast(res.seqs);
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try zmsa.msa.writeAlignment(&aw.writer, out_fmt, ids, descs, out_rows, wrap_width);
    try zmsa.msa.writeOutputFile(alloc, io, out_path, aw.written());

    if (json_summary) {
        std.debug.print(
            "{{\"n_seqs\":{d},\"original_cols\":{d},\"kept_cols\":{d},\"gt\":{d:.4},\"st\":{d:.4},\"cons\":{d:.2}}}\n",
            .{ seqs.records.len, res.original_cols, res.kept_cols, opts.gt, opts.st, opts.cons },
        );
    }
}

fn cmdStats(alloc: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var neff_thr: f64 = 0.80;
    var json_out = false;

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        if (std.mem.eql(u8, a, "-i") or std.mem.eql(u8, a, "--input")) {
            input_path = nextArg(args, &i, a);
        } else if (std.mem.eql(u8, a, "--neff-thr")) {
            neff_thr = parseFloat(a, nextArg(args, &i, a));
        } else if (std.mem.eql(u8, a, "--json")) {
            json_out = true;
        } else if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else if (a.len > 0 and a[0] != '-') {
            input_path = a;
        } else {
            fail("unknown flag for stats: {s}", .{a});
        }
    }

    const in_path = input_path orelse fail("stats requires an input alignment", .{});
    var seqs = try zmsa.msa.loadFile(alloc, io, in_path, false);
    defer seqs.deinit();
    if (!seqs.isAligned()) fail("input sequences do not have equal lengths (not aligned)", .{});

    const enc_list = try alloc.alloc([]const u8, seqs.records.len);
    defer alloc.free(enc_list);
    for (seqs.records, 0..) |r, idx| enc_list[idx] = r.encoded;

    const st = try zmsa.trim.computeStats(alloc, enc_list, neff_thr);
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    const w = &aw.writer;
    if (json_out) {
        try w.print(
            \\{{"n_seqs":{d},"n_cols":{d},"total_residues":{d},"total_gaps":{d},"gap_fraction":{d:.6},"depth_min":{d},"depth_mean":{d:.4},"depth_max":{d},"neff":{d:.4},"neff_threshold":{d:.4},"mean_pid":{d:.6},"min_pid":{d:.6},"max_pid":{d:.6},"pairs_sampled":{d},"mean_entropy":{d:.6},"conserved_cols_90":{d}}}
            \\
        , .{
            st.n_seqs,
            st.n_cols,
            st.total_residues,
            st.total_gaps,
            st.gap_fraction,
            st.depth_min,
            st.depth_mean,
            st.depth_max,
            st.neff,
            st.neff_threshold,
            st.mean_pid,
            st.min_pid,
            st.max_pid,
            st.pairs_sampled,
            st.mean_entropy,
            st.conserved_cols_90,
        });
    } else {
        try w.print("Sequences:          {d}\n", .{st.n_seqs});
        try w.print("Columns:            {d}\n", .{st.n_cols});
        try w.print("Total residues:     {d}\n", .{st.total_residues});
        try w.print("Gap fraction:       {d:.4}\n", .{st.gap_fraction});
        try w.print("Depth (min/avg/max): {d} / {d:.2} / {d}\n", .{ st.depth_min, st.depth_mean, st.depth_max });
        try w.print("Neff (@{d:.2}):       {d:.2}\n", .{ st.neff_threshold, st.neff });
        try w.print("Pairwise ID (avg):  {d:.4} (min {d:.4}, max {d:.4}, pairs {d})\n", .{ st.mean_pid, st.min_pid, st.max_pid, st.pairs_sampled });
        try w.print("Mean entropy (nat): {d:.4}\n", .{st.mean_entropy});
        try w.print("Conserved >=90%:    {d}\n", .{st.conserved_cols_90});
    }
    try writeStdout(io, aw.written());
}
