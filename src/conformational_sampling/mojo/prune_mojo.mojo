"""Greedy conformer pruning as a Python extension module; see pruning.py."""
from std.math import sqrt
from std.os import abort
from std.python import PythonObject
from std.python.bindings import PythonModuleBuilder

from max.algorithm import parallelize
from rmsd_kernel import is_duplicate

comptime W = 8
comptime BLOCK = 256


@export
def PyInit_prune_mojo() abi(.c) -> PythonObject:
    try:
        var m = PythonModuleBuilder("prune_mojo")
        m.def_function[prune]("prune")
        return m.finalize()
    except e:
        abort(String("failed to create module: ", e))


@inline(.always)
def dot(a: ImmPointer[Float64, _], b: ImmPointer[Float64, _], m: Int) -> Float64:
    var acc = SIMD[.float64, W](0)
    var q = 0
    while q + W <= m:
        acc = a.unsafe_offset(q).unsafe_load[width=W]().fma(
            b.unsafe_offset(q).unsafe_load[width=W](), acc
        )
        q += W
    var t = acc.reduce_add()
    while q < m:
        t += a.unsafe_offset(q)[] * b.unsafe_offset(q)[]
        q += 1
    return t


def matches_any(
    x: ImmPointer[Float64, _],
    perms: ImmPointer[Int64, _],
    g: Span[Float64, _],
    kept: Span[Int, _],
    i: Int,
    m: Int,
    k: Int,
    thr: Float64,
    align: Bool,
) -> Bool:
    """Whether conformer `i` is within `thr` of any conformer in `kept`."""
    if len(kept) == 0:
        return False
    var y = List[Float64](length=k * 3 * m, fill=0)
    for p in range(k):
        for q in range(m):
            var src = Int(perms.unsafe_offset(p * m + q)[])
            for d in range(3):
                y[(p * 3 + d) * m + q] = x.unsafe_offset((i * 3 + d) * m + src)[]
    var yp = y.unsafe_ptr()
    var ri = sqrt(g[i])
    var slack = thr * sqrt(Float64(m))
    # Newest first: neighbours in generation order tend to be similar.
    for idx in range(len(kept) - 1, -1, -1):
        var j = kept[idx]
        if abs(ri - sqrt(g[j])) >= slack:
            continue
        var e0 = (g[i] + g[j]) / 2
        var l_cut = e0 - Float64(m) * thr * thr / 2
        var xj = x.unsafe_offset(j * 3 * m)
        for p in range(k):
            var yq = yp.unsafe_offset(p * 3 * m)
            if align:
                var s = Array[Float64, 9](fill=0)
                for r in range(3):
                    for c in range(3):
                        s[r * 3 + c] = dot(yq.unsafe_offset(r * m), xj.unsafe_offset(c * m), m)
                if is_duplicate(s, e0, l_cut):
                    return True
            elif dot(yq, xj, 3 * m) > l_cut:
                return True
    return False


def prune(
    coords: PythonObject,
    perms: PythonObject,
    threshold: PythonObject,
    align: PythonObject,
    workers: PythonObject,
) raises -> PythonObject:
    """Greedy pruning; `coords` is (n, 3, m) float64, centred when aligning."""
    var n = Int(py=coords.shape[0])
    var m = Int(py=coords.shape[2])
    var k = Int(py=perms.shape[0])
    var thr = Float64(py=threshold)
    var al = Bool(py=align)
    var nw = Int(py=workers)
    # SAFETY: the caller holds both arrays for the whole call.
    var x = ImmPointer[Float64, ImmUnsafeUntrackedOrigin](
        unsafe_from_address=Int(py=coords.ctypes.data)
    )
    var pm = ImmPointer[Int64, ImmUnsafeUntrackedOrigin](
        unsafe_from_address=Int(py=perms.ctypes.data)
    )
    var g = List[Float64](length=n, fill=0)
    for i in range(n):
        var xi = x.unsafe_offset(i * 3 * m)
        g[i] = dot(xi, xi, 3 * m)
    var kept = List[Int]()
    var dup = List[UInt8](length=BLOCK, fill=0)
    for start in range(0, n, BLOCK):
        var size = min(BLOCK, n - start)
        var flags = dup.unsafe_ptr()

        def work(t: Int) {imm}:
            flags.unsafe_offset(t)[] = UInt8(
                1 if matches_any(x, pm, g, kept, start + t, m, k, thr, al) else 0
            )

        parallelize(work, size, nw)
        # Same answer as the serial loop: survivors are still compared, in
        # order, with conformers kept earlier in this block.
        var fresh = List[Int]()
        for t in range(size):
            if dup[t] == 0 and not matches_any(x, pm, g, fresh, start + t, m, k, thr, al):
                fresh.append(start + t)
        for v in fresh:
            kept.append(v)
    var out: PythonObject = []
    for v in kept:
        out.append(v)
    return out
