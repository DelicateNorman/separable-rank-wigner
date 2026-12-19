"""A rank-two recovery family; no optimization is used."""

import mpmath as mp


def run(L):
    n = L**3
    length = int(mp.sqrt(L))
    first = L - length

    def ratio(j):
        return mp.exp(mp.loggamma(j + mp.mpf("0.5")) - mp.loggamma(j + 1))

    def h(j):
        return (2 * mp.sqrt(2) / mp.pi) * ratio(j)

    def cost(j):
        return 2 * mp.sqrt(2) / ((j + mp.mpf("0.5")) * ratio(j))

    hi = mp.fsum(1 / h(n - j) for j in range(L, 2 * L)) / L**2
    lo = 1 / h(first) + 1 / h(L) + 4 * mp.fsum(1 / h(i) for i in range(first + 1, L))
    amp2 = 2 * hi / lo
    low_loss = mp.fsum(cost(i) for i in range(first, L)) * amp2
    high_loss = (
        mp.fsum(cost(n - j) * (min(L, 2 * L - j) ** 2) for j in range(1, 2 * L)) / L**2
    )
    scale = mp.sqrt(L) / (2 * mp.sqrt(2))
    return low_loss * scale, high_loss * scale


if __name__ == "__main__":
    mp.mp.dps = 45
    print("L   scaled low  scaled high  total   (limit 11/6)")
    for L in (4, 16, 64, 256, 1024, 4096):
        a, b = run(L)
        print(L, *(mp.nstr(v, 12) for v in [a, b, a + b]))
