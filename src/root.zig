//! zmsa — Ultra-fast pure-Zig FAMSA-2–style Multiple Sequence Alignment & Trimming Engine.

pub const alphabet = @import("alphabet.zig");
pub const lcs = @import("lcs.zig");
pub const msa = @import("msa.zig");
pub const tree = @import("tree.zig");
pub const profile = @import("profile.zig");
pub const @"align" = @import("align.zig");
pub const trim = @import("trim.zig");

test {
    _ = alphabet;
    _ = lcs;
    _ = msa;
    _ = tree;
    _ = profile;
    _ = @"align";
    _ = trim;
}
