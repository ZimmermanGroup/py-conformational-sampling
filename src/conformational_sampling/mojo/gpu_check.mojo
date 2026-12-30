"""GPU version of the pruning inner step: is conformer i near any kept conformer?"""
from std.math import ceildiv, sqrt

from max.gpu import global_idx
from max.gpu.host import DeviceContext
from rmsd_kernel import is_duplicate

comptime T = DType.float32


def near_kept(
    x: ImmPointer[Float32, ImmUnsafeUntrackedOrigin],
    kept: ImmPointer[Float32, ImmUnsafeUntrackedOrigin],
    gx: ImmPointer[Float32, ImmUnsafeUntrackedOrigin],
    gk: ImmPointer[Float32, ImmUnsafeUntrackedOrigin],
    perms: ImmPointer[Int32, ImmUnsafeUntrackedOrigin],
    flags: MutPointer[UInt8, MutUnsafeUntrackedOrigin],
    n_new: Int32,
    n_kept: Int32,
    m: Int32,
    k: Int32,
    thr: Float32,
):
    """One thread per (new, kept) pair; writes 1 to flags[new] on a match."""
    var t = global_idx.x
    if t >= Int(n_new) * Int(n_kept):
        return
    var i = t // Int(n_kept)
    var j = t % Int(n_kept)
    var na = Int(m)
    var gi = gx.unsafe_offset(i)[]
    var gj = gk.unsafe_offset(j)[]
    if abs(sqrt(gi) - sqrt(gj)) >= thr * sqrt(Float32(na)):
        return
    var e0 = (gi + gj) / 2
    var l_cut = e0 - Float32(na) * thr * thr / 2
    var xi = x.unsafe_offset(i * 3 * na)
    var xj = kept.unsafe_offset(j * 3 * na)
    for p in range(Int(k)):
        var s = Array[Float32, 9](fill=0)
        for q in range(na):
            var src = Int(perms.unsafe_offset(p * na + q)[])
            for r in range(3):
                var a = xi.unsafe_offset(r * na + src)[]
                for c in range(3):
                    s[r * 3 + c] += a * xj.unsafe_offset(c * na + q)[]
        if is_duplicate(s, e0, l_cut):
            flags.unsafe_offset(i)[] = 1
            return


def main() raises:
    comptime N = 256
    comptime M = 45
    var ctx = DeviceContext()
    print("device:", ctx.name())
    var x = ctx.enqueue_create_buffer[T](N * 3 * M)
    var g = ctx.enqueue_create_buffer[T](N)
    var pm = ctx.enqueue_create_buffer[.int32](M)
    var fl = ctx.enqueue_create_buffer[.uint8](N)
    x.enqueue_fill(1.0)
    g.enqueue_fill(3.0 * M)
    pm.enqueue_fill(0)
    fl.enqueue_fill(0)
    ctx.enqueue_function[near_kept](
        x, x, g, g, pm, fl, Int32(N), Int32(N), Int32(M), Int32(1), Float32(1.0),
        grid_dim=ceildiv(N * N, 256),
        block_dim=256,
    )
    ctx.synchronize()
    with fl.map_to_host() as h:
        var total = 0
        for i in range(N):
            total += Int(h[i])
        print("flagged", total, "of", N)
