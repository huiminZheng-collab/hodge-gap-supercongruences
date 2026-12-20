"""Verify the nullity recursion by elimination in F_3, Python 3.10+."""


def nullity(b):
    if b <= 3:
        return 0
    a = 3
    while 3*a < b:
        a *= 3
    if b <= 2*a:
        return min(b-a, 2*a-b, (a-3)//2)
    return nullity(3*a-b)


def insert(basis, x, y):
    # Bit masks x and y specify entries 1 and 2 respectively.
    while x | y:
        pivot = (x | y) & -(x | y)
        if y & pivot:
            x, y = y, x
        if pivot not in basis:
            # Save the negative of the normalized row.
            basis[pivot] = y, x
            return
        u, v = basis[pivot]
        z, w = ~(x | y), ~(u | v)
        x, y = (x & w) | (u & z) | (y & v), (y & w) | (v & z) | (x & u)


def ranks(n):
    # Each prefix is spanned by echelon rows with distinct leading entries.
    # Truncation to b columns retains precisely pivots to the left of b.
    basis = {}
    pascal = [1]*n
    for i in range(n):
        if i:
            for j in range(1, n):
                pascal[j] = (pascal[j]+pascal[j-1]) % 3
        row = [0, 0, 0]
        for j in range(i % 2, n, 2):
            row[(i+j+2)*pascal[j] % 3] |= 1 << j
        insert(basis, row[1], row[2])
        yield sum(pivot < (1 << (i+1)) for pivot in basis)


if __name__ == '__main__':
    print("max-size invertible-sizes max-nullity first-singular")
    count = largest = first = 0
    step = 3
    for b, rank in enumerate(ranks(3**7), 1):
        defect = b-rank
        if defect != nullity(b):
            raise ArithmeticError((b, defect, nullity(b)))
        if not defect:
            count += 1
        elif not first:
            first = b
        largest = max(largest, defect)
        if b == step:
            print(b, count, largest, first or "-")
            step *= 3
