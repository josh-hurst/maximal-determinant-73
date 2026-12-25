from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so the checks are active.")

rows = Path(__file__).with_name("M73.txt").read_text().splitlines()
assert len(rows) == 73
assert all(len(r) == 73 and set(r) <= {"+", "-"} for r in rows)
M = [[1 if s == "+" else -1 for s in r] for r in rows]
A = [row[:] for row in M]
previous = 1
for k in range(72):
    p = next(i for i in range(k, 73) if A[i][k])
    A[k], A[p] = A[p], A[k]
    pivot = A[k][k]
    for i in range(k+1, 73):
        for j in range(k+1, 73):
            value = pivot*A[i][j] - A[i][k]*A[k][j]
            A[i][j], remainder = divmod(value, previous)
            assert remainder == 0
    previous = pivot
assert abs(A[-1][-1]) == 182 * 18**35 * 2**72

top = [[s for s in pattern for _ in range(18)]
       for pattern in [(1,1,-1,-1), (1,-1,1,-1), (1,-1,-1,1)]]
N = top + [row[1:] for row in M[4:]]
for i, row in enumerate(N):
    for other in N[:i]:
        assert sum(x*y for x, y in zip(row, other)) == 0
assert sorted(map(sum, N)) == [0]*3 + [8]*65 + [16]*4
print("Determinant, orthogonality and row sums verified.")
