"""secp256k1 constants and classical reference point arithmetic."""

P256 = 2**256 - 2**32 - 977
ORDER = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
G = (0x79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798,
     0x483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8)


def add(a, b, mod=P256, curve_a=0):
    if a is None: return b
    if b is None: return a
    x, y = a; u, v = b
    if x == u and (y + v) % mod == 0: return None
    slope = ((3*x*x + curve_a) * pow(2*y, -1, mod) if a == b else (v-y) * pow((u-x) % mod, -1, mod)) % mod
    xr = (slope*slope-x-u) % mod
    return xr, (slope*(x-xr)-y) % mod


def mul(k, point=G, mod=P256, curve_a=0):
    result = None
    while k:
        if k & 1: result = add(result, point, mod, curve_a)
        point = add(point, point, mod, curve_a)
        k >>= 1
    return result
