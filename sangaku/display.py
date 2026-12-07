"""How each base figure is presented to a reader: coordinates (scale, origin), names of its parts."""
import sympy as sp

h = sp.Rational(1, 2)
SQUARE = dict(scale=1, origin=(0, 0), setup='正方形の一辺を 1 とし、左下の頂点を原点、右向きを x、上向きを y とする。',
              walls=['下の辺', '右の辺', '上の辺', '左の辺'], unit_len=1)
TRI = dict(scale=2, origin=(0, 0), setup='正三角形の一辺を 2 とし、底辺の左端を原点、右向きを x、上向きを y とする。',
           walls=['底辺', '右の辺', '左の辺'], unit_len=2)
DISK = dict(scale=2, origin=(h, h), setup='外円の半径を 1（直径 2）とし、中心を原点、右向きを x、上向きを y とする。',
            walls=[], unit_len=2)
DISP = {
    'S0': dict(SQUARE, extra=[]),
    'S1': dict(SQUARE, extra=['左下の頂点を中心とする四分円', '右下の頂点を中心とする四分円']),
    'S2': dict(SQUARE, extra=['下の辺を直径とする半円']),
    'S3': dict(SQUARE, extra=['右上がりの対角線', '右下がりの対角線']),
    'S4': dict(SQUARE, extra=['左下の頂点を中心とする四分円']),
    'S5': dict(SQUARE, extra=['下の半円', '右の半円', '上の半円', '左の半円']),
    'S6': dict(SQUARE, extra=['対角線']),
    'S7': dict(SQUARE, extra=['下の半円', '上の半円']),
    'T0': dict(TRI, extra=[]),
    'T1': dict(TRI, extra=['垂線']),
    'R0': dict(scale=4, origin=(0, 0), setup='股（横の辺）を 4、鈎（縦の辺）を 3、弦を 5 とし、直角の頂点を原点とする。',
               walls=['股', '弦', '鈎'], extra=[], unit_len=4),
    'D0': dict(DISK, extra=['外円', '横の直径', '縦の直径']),
    'D1': dict(DISK, extra=['外円', '左の中円', '右の中円']),
    'D2': dict(DISK, extra=['外円', '直径', '中心の円']),
}
CIRCLE_NAMES = '甲乙丙丁戊己庚辛壬癸'


def axis_name(a, b):
    if abs(float(b)) < 1e-12:
        return '左右の対称軸'
    if abs(float(a)) < 1e-12:
        return '上下の対称軸'
    return '斜めの対称軸'

DISP.update({
    'Q0': dict(scale=1, origin=(0, 0), setup='四分円の半径を 1 とし、中心（直角の頂点）を原点とする。',
               walls=['下の半径', '左の半径'], extra=['弧'], unit_len=1),
    'H0': dict(scale=2, origin=(h, 0), setup='半円の半径を 1（直径 2）とし、直径の中点を原点とする。',
               walls=['直径'], extra=['弧'], unit_len=2),
    'L0': dict(scale=2, origin=(0, 0), setup='長方形の横を 2、縦を 1 とし、左下の頂点を原点とする。',
               walls=['下の辺', '右の辺', '上の辺', '左の辺'], extra=[], unit_len=2),
    'E0': dict(scale=1, origin=(0, 0), setup='直角をはさむ辺を 1 とし、直角の頂点を原点とする。',
               walls=['下の辺', '斜辺', '左の辺'], extra=[], unit_len=1),
    'X0': dict(scale=2, origin=(h, h), setup='正六角形の一辺を 1 とし、中心を原点とする。',
               walls=['右上の辺', '上の辺', '左上の辺', '左下の辺', '下の辺', '右下の辺'], extra=[], unit_len=1),
})
for _b in ['S1', 'S2', 'S4', 'D1', 'Q0']:
    DISP[_b + 'a'] = DISP[_b]
