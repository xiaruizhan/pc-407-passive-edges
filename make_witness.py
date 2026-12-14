"""Produce the PC-407 numerical proposal on stdout. No task package required.

The row-2 Schur complement selects the slow pole. Floating point is used
only to propose integer disks. The registered verifier checks them exactly.
"""
import json

SCALE = 1 << 20
TARGET = 795584
TICKS = 10**9


def slow(u):
    """Use the positive-y material convention of PC-407."""
    d = 2*u/(1+u*u)
    m = d*u
    v = 0j
    for _ in range(25):
        a = 7j+v
        v = 1/(a+2*d-m*m/a)-m*m/(7j-m*m/a)
    return -(d+v).conjugate()


def witness():
    cells = []
    start = 0
    prev_radius = 0
    while start < TARGET:
        # The real part reaches the gap edge between 795594 and 795595.
        width = max(1, min(10500, (795594-start)//14, TARGET-start))
        center = slow((start+width/2)/SCALE)
        radius = 4350*width
        if width == 1:
            # Allow for half of the previous disk plus its center shift.
            radius = max(3600, (prev_radius+1)//2+650)
        start += width
        cells.append(dict(end=start,
                          center=[round(center.real*TICKS), round(center.imag*TICKS)],
                          radius=radius))
        prev_radius = radius
    return dict(cells=cells)


if __name__ == "__main__":
    print('{"cells":[\n'+',\n'.join(json.dumps(cell, separators=(',', ':'))
                                     for cell in witness()['cells'])+'\n]}')
