"""Pairwise kernels shared by the CPU and GPU pruning paths."""


@inline(.always)
def is_duplicate[
    dt: DType, //
](s: Array[Scalar[dt], 9], e0: Scalar[dt], l_cut: Scalar[dt]) -> Bool:
    """Whether the largest QCP eigenvalue (Theobald 2005) exceeds `l_cut`.

    That is equivalent to minimum RMSD < threshold when
    `l_cut = e0 - n_atoms * threshold**2 / 2`.
    """
    var f2: Scalar[dt] = 0
    for i in range(9):
        f2 += s[i] * s[i]
    # The eigenvalue is at most the sum of singular values, itself at most
    # sqrt(3) times the Frobenius norm, so most pairs stop here.
    if l_cut > 0 and 3 * f2 <= l_cut * l_cut:
        return False
    var c2 = -2 * f2
    var a = s[0] + s[4] + s[8]
    var b = s[5] - s[7]
    var c = s[6] - s[2]
    var d = s[1] - s[3]
    var e = s[0] - s[4] - s[8]
    var f = s[1] + s[3]
    var g = s[6] + s[2]
    var h = -s[0] + s[4] - s[8]
    var i = s[5] + s[7]
    var j = -s[0] - s[4] + s[8]
    var c1 = 8 * (
        s[0] * (s[5] * s[7] - s[4] * s[8])
        + s[1] * (s[3] * s[8] - s[5] * s[6])
        + s[2] * (s[4] * s[6] - s[3] * s[7])
    )
    var m0 = h * j - i * i
    var m1 = f * j - i * g
    var m2 = f * i - h * g
    var n0 = c * j - i * d
    var n1 = c * i - h * d
    var n2 = c * g - f * d
    var c0 = (
        a * (e * m0 - f * m1 + g * m2)
        - b * (b * m0 - f * n0 + g * n1)
        + c * (b * m1 - e * n0 + g * n2)
        - d * (b * m2 - e * n1 + f * n2)
    )
    # Newton from above decreases monotonically to the largest root.
    var l = e0
    for _ in range(50):
        if l <= l_cut:
            return False
        var l2 = l * l
        var q = (l2 + c2) * l
        var p = (q + c1) * l + c0
        var dp = 4 * l2 * l + 2 * c2 * l + c1
        if dp <= 0:
            break
        var step = p / dp
        l -= step
        if abs(step) < 1e-6 * abs(l):
            break
    return l > l_cut
