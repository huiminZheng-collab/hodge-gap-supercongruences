"""Finite examples for the proof. All arithmetic is exact and uses the standard library."""
from fractions import Fraction as F
from math import comb


def require(condition, item):
    if not condition:
        raise ArithmeticError(item)


def valuation(x):
    def exponent(n):
        if n == 0:
            raise ArithmeticError("zero")
        return (n & -n).bit_length() - 1
    return exponent(x.numerator) - exponent(x.denominator)


def sample(d, length):
    total = F(0)
    for j in range(length):
        total += (-1)**j * F(comb(2*j, j), 4**j)**d
    return total


def predicted(d, m, p, a, half):
    z = m*p**a
    return d*(z.bit_count()-z if half else z.bit_count()+valuation(m)+1-2*z)


count = 0
for p in (3, 5, 7, 11, 13):
    for d in (1, 2, 3, 4, 5):
        for m in (1, 2, 3, 4, 5):
            for a in range(5):
                M = m*p**a
                if M > 300:
                    break
                for half in (False, True):
                    if half and M % 2 == 0:
                        continue
                    v = valuation(sample(d, (M+1)//2 if half else M))
                    require(v == predicted(d, m, p, a, half), (p, d, m, a, half))
                    count += 1
print("exact last-term valuations", count)

# Same tangent, distinct maps. [t^n](G(t+t^2)-G(t)) has last contribution
# (n-1)g(n-1). Use actual rational sums at the first few layers.
values = [sample(3, 3**a) for a in range(7)]
for n in range(2, 8):
    coeff = sum(comb(a, n-a)*values[a] for a in range((n+1)//2, n))
    require(valuation(coeff) == valuation((n-1)*values[n-1]), n)
print("same-tangent leading term verified for n=2..7")

# Extract residues independently via the expansion of G(zeta*t^(H/h)).
# The h=3 weights live in Q[w] with 1+w+w^2=0. h=2 uses -1.
H = 6
for h in (2, 3):
    roots = (1, -1) if h == 2 else ((1, 0), (0, 1), (-1, -1))
    for b in range(h):
        result = {}
        for a, v in enumerate(values):
            terms = [roots[(k*(a-b)) % h] for k in range(h)]
            if h == 3:
                require(sum(y for x, y in terms) == 0, b)
                terms = [x for x, y in terms]
            value = v*sum(terms)/h
            if value:
                result[(a-b)*(H//h)] = value
        require(result == {k*H: v for k, v in enumerate(values[b::h])}, (h, b))
print("Fourier extraction h=2,3 H=6 all residues verified")

# p=3. Compare S_3(3^(a-1)) with F_2(3^a) after dropping the common -2*3^a.
x = 1
wins = [0, 0, 0]
ties = []
for a in range(1, 4097):
    left = 3*(x.bit_count()+1)
    x *= 3
    right = 2*x.bit_count()
    wins[0 if left < right else 1 if right < left else 2] += 1
    if left == right and len(ties) < 8:
        ties.append(a)
require(wins == [0, 4095, 1], wins)
print("collision example a=1..4096 smaller valuation [S,F,tie]", wins)
print("first ties", ties)

for m, a, order in [(1, 1, 1), (7, 2, 0), (85, 1, -1)]:
    M = m*3**(a-1)
    left = valuation(sample(3, M))
    right = valuation(sample(2, (3*M+1)//2))
    require((left > right)-(left < right) == order, (m, a))
    print("direct comparison m,a", m, a, "v2(S),v2(F)", left, right)

# Finite example of the two simultaneous requirements in Lemma 3.1.
N = 8192
x = 3**N
best = current = 0
for a in range(N, 2*N+1):
    good = x.bit_count() >= 4 and valuation((a+1)*(a+7)) <= 9
    current = current+1 if good else 0
    best = max(best, current)
    x *= 3
require(best >= 64, best)
print("simultaneous block in [8192,16384], longest length", best)
