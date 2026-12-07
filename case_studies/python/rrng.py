import numpy as np
class RRNG:
    """Emulates R's default Mersenne-Twister + Inversion: set.seed, runif, rnorm."""
    def __init__(self, seed):
        s = np.uint32(seed)
        seed = int(seed) & 0xffffffff
        for _ in range(50):
            seed = (69069 * seed + 1) & 0xffffffff
        key = []
        for _ in range(625):
            seed = (69069 * seed + 1) & 0xffffffff
            key.append(seed)
        mt = np.array(key[1:], dtype=np.uint32)   # dummy[0]=mti set to 624 by FixupSeeds
        self.bg = np.random.MT19937()
        self.bg.state = {'bit_generator': 'MT19937', 'state': {'key': mt, 'pos': 624}}
    def _raw(self, n):
        return self.bg.random_raw(n).astype(np.float64)
    def unif(self, n):
        u = self._raw(n) * 2.3283064365386963e-10
        u = np.where(u <= 0.0, 0.5 * 2.328306437080797e-10, u)
        u = np.where(1.0 - u <= 0.0, 1.0 - 0.5 * 2.328306437080797e-10, u)
        return u
    def runif(self, n, a=0.0, b=1.0):
        return a + (b - a) * self.unif(n)
    def rnorm(self, n, mu=0.0, sd=1.0):
        from scipy.stats import norm
        BIG = 134217728
        out = np.empty(n)
        for i in range(n):
            u = self.unif(1)[0]
            u = int(BIG * u) + self.unif(1)[0]
            out[i] = norm.ppf(u / BIG)
        return mu + sd * out
if __name__ == '__main__':
    r = RRNG(12345); print(r.runif(3))
    r = RRNG(42); print(r.runif(2))
    r = RRNG(12345); print(r.rnorm(3))

import math
class RBeta:
    """R's rbeta (Cheng 1978, algorithm BC for min(a,b) <= 1) using RRNG."""
    def __init__(self, rng): self.r = rng
    def draw(self, aa, bb):
        a = min(aa, bb); b = max(aa, bb); alpha = a + b
        expmax = 709.782712893384
        beta = 1.0 / a; delta = 1.0 + b - a
        k1 = delta * (0.0138889 + 0.0416667 * a) / (b * beta - 0.777778)
        k2 = 0.25 + (0.5 + 0.25 / delta) * a
        assert a <= 1.0
        def vw(u1, AA):
            v = beta * math.log(u1 / (1.0 - u1))
            w = AA * math.exp(v) if v <= expmax else 1.7976931348623157e308
            if math.isinf(w): w = 1.7976931348623157e308
            return v, w
        while True:
            u1 = self.r.unif(1)[0]; u2 = self.r.unif(1)[0]
            if u1 < 0.5:
                y = u1 * u2; z = u1 * y
                if 0.25 * u2 + z - y >= k1: continue
            else:
                z = u1 * u1 * u2
                if z <= 0.25:
                    v, w = vw(u1, b); break
                if z >= k2: continue
            v, w = vw(u1, b)
            if alpha * (math.log(alpha / (a + w)) + v) - 1.3862944 >= math.log(z): break
        return a / (a + w) if aa == a else w / (b + w)
