"""Make a retention-time slice of a diaPASEF .d folder without copying its
binary: a copy of analysis.tdf that lists only the frames of whole DIA cycles
between two times, renumbered from 1, next to a symlink to the original
analysis.tdf_bin. alpharaw (and so alphaDIA) reads only the frames listed in
analysis.tdf, so the slice needs memory in proportion to its own events.

Frame times are shifted so the slice starts one frame interval after 0, as a
run does: alpharaw adds a frame 0 at time 0, and alphaDIA takes the cycle time
as the mean step of every cycle-th frame time, so a slice that kept the run's
times (85 min onwards) gets a cycle time of 12 s instead of 1.8 s and RT
kernels seven times too narrow. The shift is written to <out.d>/rt_offset_s.txt
and has to be added to the RTs alphaDIA reports.

    slice_d.py <in.d> <out.d> <start_min> <end_min>
"""
import os
import sqlite3
import sys

src, dst, start, end = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
os.makedirs(dst)
os.symlink(os.path.realpath(os.path.join(src, 'analysis.tdf_bin')),
           os.path.join(dst, 'analysis.tdf_bin'))

with sqlite3.connect(f'file:{os.path.join(src, "analysis.tdf")}?mode=ro', uri=True) as a, \
        sqlite3.connect(os.path.join(dst, 'analysis.tdf')) as b:
    a.backup(b)

c = sqlite3.connect(os.path.join(dst, 'analysis.tdf'))
# first MS1 frame at or after start; last frame before the first MS1 frame at or after end
first = c.execute('select min(Id) from Frames where MsMsType = 0 and Time >= ?', (start * 60,)).fetchone()[0]
stop = c.execute('select min(Id) from Frames where MsMsType = 0 and Time >= ?', (end * 60,)).fetchone()[0]
last = (stop - 1) if stop else c.execute('select max(Id) from Frames').fetchone()[0]
shift = first - 1
# time of the frame before the slice, so the first frame keeps its usual distance to 0
t_offset = c.execute('select Time from Frames where Id = ?', (first - 1,)).fetchone()
t_offset = t_offset[0] if t_offset else 0.0
big = 1 << 30
for table, col in (('Frames', 'Id'), ('DiaFrameMsMsInfo', 'Frame'), ('FrameProperties', 'Frame')):
    c.execute(f'delete from {table} where {col} < ? or {col} > ?', (first, last))
    # two steps, so renumbered ids never collide with ids not yet renumbered
    c.execute(f'update {table} set {col} = {col} + ?', (big,))
    c.execute(f'update {table} set {col} = {col} - ? - ?', (big, shift))
c.execute('update Frames set Time = Time - ?', (t_offset,))
c.commit()
with open(os.path.join(dst, 'rt_offset_s.txt'), 'w') as f:
    f.write(f'{t_offset!r}\n')
n, events, t0, t1 = c.execute('select count(*), sum(NumPeaks), min(Time), max(Time) from Frames').fetchone()
c.execute('vacuum')
c.close()
print(f'{dst}: frames {first}-{last} of {src} renumbered 1-{n}, '
      f'{(t0 + t_offset) / 60:.1f}-{(t1 + t_offset) / 60:.1f} min of the run, '
      f'times shifted by -{t_offset:.3f} s, {events / 1e9:.2f} G events')
