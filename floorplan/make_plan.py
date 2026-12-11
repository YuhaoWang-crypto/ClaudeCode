"""Generate the corrected 2-D lab floor plan (SVG). Units: feet; +x east, +y south."""
import math

S = 22            # px per foot
OX, OY = 60 + 3 * S, 96
FONT = "'WenQuanYi Zen Hei','Noto Sans CJK SC','PingFang SC','Microsoft YaHei',sans-serif"
out = []


def P(x, y):
    return OX + x * S, OY + y * S


def poly(pts, fill="none", stroke="#2b2b2b", sw=4, dash=None, extra=""):
    d = " ".join(f"{P(x, y)[0]:.1f},{P(x, y)[1]:.1f}" for x, y in pts)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<polygon points="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{da} {extra}/>')


def rect(x, y, w, h, fill="#fff", stroke="#555", sw=1.6, dash=None, rx=3):
    X, Y = P(x, y)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<rect x="{X:.1f}" y="{Y:.1f}" width="{w*S:.1f}" height="{h*S:.1f}" rx="{rx}" '
               f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{da}/>')


def text(x, y, s, size=12, weight=400, fill="#222", anchor="middle", rot=0):
    X, Y = P(x, y)
    tr = f' transform="rotate({rot} {X:.1f} {Y:.1f})"' if rot else ""
    lines = s.split("\n")
    y0 = Y - (len(lines) - 1) * size * 0.6
    for i, ln in enumerate(lines):
        out.append(f'<text x="{X:.1f}" y="{y0 + i*size*1.2 + size*0.35:.1f}" font-size="{size}" '
                   f'font-weight="{weight}" fill="{fill}" text-anchor="{anchor}"{tr}>{ln}</text>')


def item(x, y, w, h, label, fill="#fff", size=10.5, dash=None, stroke="#555", weight=400):
    rect(x, y, w, h, fill=fill, dash=dash, stroke=stroke)
    text(x + w / 2, y + h / 2, label, size=size, weight=weight)


def circle(x, y, r, fill, stroke="#444", label=None, size=9):
    X, Y = P(x, y)
    out.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{r*S:.1f}" fill="{fill}" stroke="{stroke}" stroke-width="1.4"/>')
    if label:
        text(x, y, label, size=size)


def line(x1, y1, x2, y2, stroke="#2b2b2b", sw=4, dash=None, cap="butt"):
    a, b = P(x1, y1), P(x2, y2)
    da = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" '
               f'stroke="{stroke}" stroke-width="{sw}" stroke-linecap="{cap}"{da}/>')


def door(h, closed, opened, gap_sw=7):
    """h: hinge; closed: leaf end when shut (on the wall line); opened: leaf end when open."""
    line(*h, *closed, stroke="#fff", sw=gap_sw)
    hx, hy = P(*h); cx, cy = P(*closed); ox, oy = P(*opened)
    r = math.hypot(cx - hx, cy - hy)
    cross = (cx - hx) * (oy - hy) - (cy - hy) * (ox - hx)
    sweep = 1 if cross > 0 else 0
    out.append(f'<path d="M{cx:.1f},{cy:.1f} A{r:.1f},{r:.1f} 0 0 {sweep} {ox:.1f},{oy:.1f}" '
               f'fill="none" stroke="#b5651d" stroke-width="1.3" stroke-dasharray="4 3"/>')
    line(*h, *opened, stroke="#b5651d", sw=3.2)


def opening(a, b):
    line(*a, *b, stroke="#fff", sw=7)


def dim(x1, y1, x2, y2, label, off=0.0, size=11, color="#c0392b", side=1):
    """Dimension line between two points, offset perpendicular by `off` feet."""
    dx, dy = x2 - x1, y2 - y1
    L = math.hypot(dx, dy)
    nx, ny = -dy / L * off, dx / L * off
    a, b = (x1 + nx, y1 + ny), (x2 + nx, y2 + ny)
    A, B = P(*a), P(*b)
    out.append(f'<line x1="{A[0]:.1f}" y1="{A[1]:.1f}" x2="{B[0]:.1f}" y2="{B[1]:.1f}" stroke="{color}" '
               f'stroke-width="1.2" marker-start="url(#tick)" marker-end="url(#tick)"/>')
    mx, my = (A[0] + B[0]) / 2, (A[1] + B[1]) / 2
    ang = math.degrees(math.atan2(B[1] - A[1], B[0] - A[0]))
    if ang > 90 or ang < -90:
        ang += 180
    w = len(label) * size * 0.62 + 8
    out.append(f'<g transform="translate({mx:.1f},{my:.1f}) rotate({ang:.1f})">'
               f'<rect x="{-w/2:.1f}" y="{-size*0.75:.1f}" width="{w:.1f}" height="{size*1.5:.1f}" rx="7" fill="#fff" stroke="{color}" stroke-width="1"/>'
               f'<text x="0" y="{size*0.36:.1f}" font-size="{size}" font-weight="700" fill="{color}" text-anchor="middle">{label}</text></g>')


# ---------------------------------------------------------------- rooms
C_FILL, B_FILL, A_FILL = "#d9f0ee", "#dff1e9", "#e3f3f8"
HATCH = "url(#hatch)"

poly([(-3, 0), (0, 0), (0, 18.15), (-3, 18.15)], fill=HATCH, sw=0)                    # NW unknown
poly([(20.05, 19.67), (47.8, 19.67), (47.8, 24.2), (20.05, 24.2)], fill=HATCH, sw=0)   # south unknown
poly([(58, 0), (64.1, 0), (64.1, 19.67), (58, 19.67)], fill=HATCH, sw=0)              # strip unknown

poly([(0, 0), (13.55, 0), (13.55, 13.5), (0, 13.5)], fill=C_FILL)                      # C
poly([(13.55, 0), (52.8, 0), (52.8, 4.92), (58, 4.92), (58, 19.67), (20.05, 19.67),
      (20.05, 13.5), (13.55, 13.5)], fill=A_FILL)                                      # A
poly([(0, 13.5), (20.05, 13.5), (20.05, 22.42), (13.97, 22.42), (13.97, 23.4), (3.3, 23.4),
      (3.3, 18.15), (0, 18.15)], fill=B_FILL)                                          # B (+ alcove)
poly([(0, 13.5), (3.3, 13.5), (3.3, 18.15), (0, 18.15)], fill="#cfe3dc", sw=0)         # alcove tint
line(3.3, 13.5, 3.3, 18.15, stroke="#7a8b85", sw=1.2, dash="5 4")
poly([(-3, 18.15), (3.3, 18.15), (3.3, 23.4), (-3, 23.4)], fill="#ececec")             # vestibule
poly([(52.8, 0), (58, 0), (58, 4.92), (52.8, 4.92)], fill="#e6e6e6")                   # WC-2
poly([(64.1, 0), (74.4, 0), (74.4, 7.0), (64.1, 7.0)], fill="#e6e6e6")                 # WC-1
poly([(47.8, 19.67), (64.1, 19.67), (64.1, 24.2), (47.8, 24.2)], fill="#e9e9e9")       # D corridor
poly([(64.1, 7.0), (74.4, 7.0), (74.4, 24.2), (64.1, 24.2)], fill="#fbefd6")           # E
# building outline
poly([(-3, 0), (74.4, 0), (74.4, 24.2), (20.05, 24.2), (20.05, 22.42), (13.97, 22.42),
      (13.97, 23.4), (-3, 23.4)], sw=7)

# ------------------------------------------------------------- C  细胞间
# north bench
rect(0, 0, 5.75, 2.5, fill="#f4f4f4", stroke="#666")
item(0.1, 0.3, 1.4, 1.6, "倒置\n显微镜", fill="#fff", size=8)
item(1.6, 0.3, 1.4, 1.6, "小型\n离心机", fill="#fff", size=8)
item(3.15, 0.3, 2.3, 1.55, "水槽", fill="#d6ebf7", size=10)
rect(3.0, 0.05, 2.65, 0.25, fill="#333", stroke="#333", rx=0)   # pegboard on wall
text(2.9, 2.15, "下柜 4'4\"", size=8.5, fill="#666")
# hood
rect(5.75, 0, 3.92, 2.75, fill="#fff3b0", stroke="#8a7a00", sw=2)
text(7.71, 0.95, "C04 通风橱", size=11.5, weight=700)
text(7.71, 1.75, "3'11\" · LAB DESIGN\n下:易燃品柜+储物柜", size=8.5, fill="#6b5d00")
# freeze dryer cabinet
item(9.72, 0, 2.11, 2.5, "C08\n冻干机\n(台式)", fill="#fbf6ea", size=9)
circle(12.85, 0.55, 0.42, "#7d8793", label=None)
text(12.85, 1.35, "气瓶\n(链固)", size=8.5)
# west wall
circle(0.55, 3.55, 0.45, "#7d8793")
text(1.75, 3.55, "CO₂气瓶", size=8.5, anchor="start")
item(0, 5.375, 2.3, 2.17, "C07\nRADOBIO\nCO₂培养箱", fill="#fff", size=8.5, stroke="#23408e")
circle(0.85, 10.6, 0.75, "#e74c3c")
text(0.85, 10.6, "生物\n危害", size=8, fill="#fff", weight=700)
item(0, 11.54, 3.2, 1.96, "台面\n电源/小仪器", fill="#f4f4f4", size=8.5)
# south wall
item(3.6, 10.85, 4.2, 2.65, "C01 生物安全柜\nLabconco\nPurifier Logic+", fill="#fff", size=9.5,
     stroke="#23408e", weight=600)
rect(8.0, 11.46, 5.55, 2.04, fill="#f4f4f4", stroke="#666")
text(10.75, 12.48, "C02/C03\npH计·读板仪·电脑", size=8.5)
# east wall
item(11.55, 9.27, 2.0, 1.75, "冰箱\n21\"", fill="#e7e9ec", size=8.5)
item(11.2, 6.6, 2.35, 2.67, "落地\n离心机\n(Thermo)", fill="#fff", size=8.5)
rect(5.7, 3.1, 1.0, 1.0, fill="#efe6d2", stroke="#999", dash="3 2")
text(6.2, 3.6, "垃圾桶", size=7.5)
text(6.6, 7.3, "C 细胞间", size=17, weight=700, fill="#0d4f4a")
text(6.6, 8.35, "（细胞培养 / 通风橱）", size=10.5, fill="#0d4f4a")
# door C (east wall, hinge north, swings into C)
door((13.55, 3.4), (13.55, 6.4), (10.55, 3.4))
text(14.3, 4.9, "门C", size=10, anchor="start", weight=700)
# C dims
dim(0, 0, 5.75, 0, "5'9\"", off=-0.75)
dim(5.75, 0, 11.83, 0, "6'1\"", off=-0.75)
dim(11.83, 0, 13.55, 0, "20½\"", off=-0.75, size=10)
dim(5.75, 2.75, 9.67, 2.75, "3'11\"", off=0.45, size=10)
dim(0, 2.5, 0, 5.375, "34½\"", off=0.6, size=10)
dim(0, 5.375, 0, 7.54, "26\"", off=0.6, size=10)
dim(0, 7.54, 0, 11.54, "4'", off=0.6, size=10)
dim(13.55, 6.6, 13.55, 9.27, "32\"", off=-0.55, size=10)
dim(13.55, 9.27, 13.55, 13.5, "3'10\"", off=-0.55, size=10)

# ------------------------------------------------------------- B 细胞操作区
text(9.0, 17.6, "B 细胞操作区", size=17, weight=700, fill="#0d4f4a")
line(3.6, 23.4, 7.0, 23.4, stroke="#7fc4e8", sw=6)        # window
text(5.3, 25.35, "外窗/窗帘", size=10)
item(7.05, 20.85, 4.25, 2.55, "B01 生物安全柜\nLabconco Logic+ (A2)", fill="#fff", size=9.5,
     stroke="#23408e", weight=600)
item(11.4, 20.95, 2.5, 2.2, "B02\nThermo\n培养箱", fill="#fff", size=9)
rect(13.97, 20.4, 6.08, 2.02, fill="#f4f4f4", stroke="#666")
rect(18.0, 17.5, 2.05, 2.9, fill="#f4f4f4", stroke="#666")
item(18.35, 18.0, 1.4, 1.3, "水槽", fill="#d6ebf7", size=8.5)
text(16.2, 21.4, "备物台(L形)", size=9.5)
item(8.6, 13.5, 2.8, 2.7, "B03 立式\n超低温冰箱\n(蓝面板)", fill="#fff", size=9, stroke="#23408e")
circle(18.9, 15.3, 0.6, "#e74c3c"); text(18.9, 15.3, "生物\n危害", size=7, fill="#fff", weight=700)
rect(17.2, 14.75, 1.0, 1.0, fill="#efe6d2", stroke="#999"); text(17.7, 15.25, "垃圾", size=7.5)
# alcove
item(0.2, 13.75, 2.45, 2.2, "B04\nRADOBIO\n(第二台)", fill="#fff", size=8.5, stroke="#23408e")
rect(0.2, 17.65, 2.3, 0.35, fill="#888", stroke="#555", rx=1)
text(1.6, 17.2, "配电箱", size=8.5)
text(1.65, 16.55, "凹位", size=9, fill="#456")
# doors
door((20.05, 17.1), (20.05, 14.1), (23.05, 17.1))                 # door B swings into A
text(23.4, 14.5, "门B EXIT", size=9.5, anchor="start", weight=700)
door((3.3, 22.6), (3.3, 19.6), (0.3, 22.6))                       # B -> vestibule, swings into vestibule
text(5.2, 19.0, "EXIT(→外门前室)", size=9, anchor="start", weight=700)
# B dims
dim(3.3, 23.4, 13.97, 23.4, "10'8\"", off=0.75)
dim(13.97, 22.42, 20.05, 22.42, "6'1\"", off=0.75, size=10)
dim(20.05, 13.5, 20.05, 22.42, "8'11\"", off=-1.55, size=10)
dim(3.3, 18.15, 3.3, 23.4, "5'3\"", off=-0.5, size=10)

# vestibule
text(0.15, 20.35, "外门前室", size=10.5, weight=700)
text(0.15, 21.05, "(报警面板/火警按钮)", size=7.5, fill="#555")
door((-3, 22.4), (-3, 19.4), (-6, 22.4))
text(-3.7, 18.8, "外门\n(EXIT)", size=10, anchor="end", weight=700)

# ------------------------------------------------------------- A 主实验室
rect(13.55, 0, 32.58, 2.5, fill="#f4f4f4", stroke="#666")
rect(14.3, 0.08, 21.25, 1.2, fill="none", stroke="#7a7a7a", dash="6 4")
text(24.9, 0.7, "吊柜(开放式) · 其中 4 组 = 11'5\"", size=9.5, fill="#555")
text(26.0, 1.85, "BioTek 读板仪 · 天平 · 涡旋 · 电泳 · 小仪器", size=10)
rect(37.6, 0.05, 2.6, 0.25, fill="#333", stroke="#333", rx=0)
text(38.9, 0.9, "沥水架", size=8.5)
item(40.6, 0.35, 2.2, 1.6, "水槽", fill="#d6ebf7", size=10)
item(44.4, 0.4, 1.5, 1.2, "急救箱", fill="#fff", size=8)
circle(47.2, 1.2, 0.75, "#ffd9b3", stroke="#e67e22")
text(47.2, 1.2, "洗眼/\n淋浴", size=8)
circle(47.2, 3.2, 0.3, "#888")
text(47.9, 3.2, "地漏", size=8, anchor="start")
circle(49.6, 1.3, 0.62, "#e74c3c"); text(49.6, 1.3, "生物\n危害", size=7, fill="#fff", weight=700)
door((52.8, 0.6), (52.8, 3.6), (49.8, 0.6))                        # WC-2 door swings into A
dim(13.55, 2.5, 35.55, 2.5, "22'0\"", off=0.55)
dim(35.55, 2.5, 46.13, 2.5, "10'7\"", off=0.55)
dim(46.13, 4.4, 52.8, 4.4, "6'8\"", off=0, size=10)

text(33.0, 6.2, "A 主实验室 / 综合实验区", size=18, weight=700, fill="#0b4a63")
item(46.0, 8.67, 12.0, 5.66, "", fill="#f0f0f0", stroke="#555")
line(46.0, 11.5, 58.0, 11.5, stroke="#999", sw=1, dash="5 4")
text(51.2, 11.5, "中央双面实验台 · 12' × 5'8\"（东端靠墙）", size=10.5, weight=600)
item(55.9, 12.0, 1.6, 1.5, "水槽", fill="#d6ebf7", size=8)
rect(53.0, 9.0, 2.9, 1.3, fill="#fff", stroke="#777", dash="4 3"); text(54.45, 9.65, "A05 台上仪器", size=8)
item(55.4, 5.4, 2.6, 2.9, "落地\n离心机\n(待确认)", fill="#fff", size=8, dash="4 3")
item(41.5, 9.6, 3.6, 3.0, "移动实验台\n/备用台", fill="#fff", size=9, dash="4 3")
circle(57.55, 18.6, 0.35, "#e74c3c"); text(57.0, 18.6, "灭火器", size=8, anchor="end")
dim(46.0, 14.33, 46.0, 19.67, "5'4\"", off=0.0, size=10)
dim(58.0, 4.92, 58.0, 19.67, "14'9\"", off=0.55, size=10)
# west part of A
item(14.85, 11.0, 2.2, 2.3, "A03\n灭菌器", fill="#fff", size=9)
item(14.85, 6.9, 3.4, 3.8, "物料纸箱\n/ 推车", fill="#fdf3dc", size=9, dash="4 3")
item(22.0, 17.25, 2.45, 2.42, "A02\nAmerigo\n-20°C", fill="#fff", size=8.5)
item(24.7, 16.95, 2.8, 2.72, "A01\nCryoPro\n-80°C", fill="#fff", size=8.5)
dim(13.55, 13.5, 20.05, 13.5, "6'6\"", off=0.55, size=10)
dim(20.05, 13.5, 20.05, 19.67, "6'2\"", off=-0.6, size=10)
# door D on south wall (swings into corridor)
door((48.3, 19.67), (51.3, 19.67), (48.3, 22.67))
text(49.8, 20.6, "门D EXIT", size=9.5, weight=700, anchor="start")
dim(51.3, 19.67, 58.0, 19.67, "6'6\"", off=-0.55, size=10)

# ------------------------------------------------------------- WC / D / E
text(55.4, 2.0, "WC-2", size=11, weight=700)
item(55.6, 3.2, 1.4, 1.4, "便器", fill="#fff", size=8)
text(69.25, 1.2, "WC-1", size=12, weight=700)
item(65.0, 2.4, 2.2, 2.4, "便器", fill="#fff", size=9)
item(70.8, 2.6, 2.6, 1.5, "洗手盆", fill="#d6ebf7", size=9)
opening((64.1, 20.3), (64.1, 23.5))
text(56.0, 22.4, "D 连接走廊（煤渣砖墙 · 粘尘垫）", size=10.5, weight=700)
dim(47.8, 24.2, 64.1, 24.2, "16'4\"", off=-0.75)
text(61.05, 11.5, "未拍摄区域\n(待核实)", size=10, fill="#666")

text(69.25, 11.2, "E 办公室 / 休息区", size=15, weight=700, fill="#7a5200")
door((66.2, 7.0), (69.2, 7.0), (66.2, 10.0))                       # E -> WC-1 (原图)
item(64.4, 16.8, 2.4, 1.8, "小冰箱", fill="#fff", size=9)
item(68.0, 13.0, 3.6, 2.2, "办公桌 / 抽屉柜", fill="#e9cfa1", size=9)
item(72.4, 12.0, 1.8, 3.4, "微波炉\n咖啡机", fill="#e9cfa1", size=8)
door((65.0, 24.2), (68.0, 24.2), (65.0, 27.2))                     # exterior door (e-lock)
text(64.6, 26.4, "外门(电子锁)", size=9.5, anchor="end", weight=700)
line(68.6, 24.2, 74.2, 24.2, stroke="#7fc4e8", sw=6)
text(71.4, 23.55, "外窗/窗帘", size=9)
item(71.8, 19.8, 2.4, 2.4, "饮水机\n+水桶", fill="#e9cfa1", size=8.5)
door((74.4, 8.0), (74.4, 11.0), (77.4, 8.0))                       # glass door from original plan
text(75.0, 12.4, "玻璃外门\n(原图标注,\n未拍摄)", size=8.5, anchor="start", fill="#555")
dim(64.1, 7.0, 64.1, 24.2, "17'2\"", off=0.55)
dim(64.1, 24.2, 74.4, 24.2, "10'4\"", off=1.15)

# ------------------------------------------------------------- legend / notes
LY = OY + 24.2 * S + 70
notes = [
    "本版依据现场照片 + 测距截图修正（重点：左上 C 细胞间）",
    "① C 北墙：台面 5'9\"（显微镜/离心机/水槽，下柜 4'4\"）→ 通风橱实宽 3'11\" → 冻干机柜；原图 6'1\" 实为“通风橱+冻干机柜”，其后 20½\" 到东墙，墙角链固气瓶。",
    "② C 西墙：台面前沿 → 34½\"（CO₂气瓶）→ RADOBIO CO₂培养箱 26\" → 4'（生物危害桶）→ 西南角台面；RADOBIO 靠墙连气瓶，不在房间中部。",
    "③ C 东墙：门C 靠东北角、向 C 内开；门 → 32\" 落地离心机 → 3'10\"（冰箱 21\" + 24½\"）→ 东南角台面（pH计/读板仪/电脑）；C01 生物安全柜在南墙中段。",
    "④ A/B 墙只有 6'2\"（门B 向 A 开），北端折角 6'6\" 再接 C/A 墙；原图在门D 两侧的 6'2\" 应在此处。Amerigo -20°C 位于 A 西南角、门B 旁。",
    "⑤ B：东墙 8'11\"，南墙 6'1\" + 台阶 + 10'8\"（窗户段）；B03 实为蓝面板立式超低温冰箱；西墙 5'3\" 段为通往外门前室的门，北侧凹位放第二台 RADOBIO 与配电箱。",
    "⑥ A：5'4\" 为岛台长边到南墙的通道；门D 东侧 6'6\" 到东南角；东墙 14'9\"；北台东端到 WC-2 门 6'8\"（洗眼/淋浴、地漏、生物危害桶）。E：西墙 17'2\"，南墙 10'4\"，走廊 D 长 16'4\"。",
    "图例：虚线框 = 照片中位置不完全确定；斜线 = 未拍摄区域；红色标注 = 实测尺寸；棕色弧线 = 门开启方向。大致按实测比例绘制，各房间由分段实测拼合，个别尺寸互有 1–3 ft 出入。",
]
for i, n in enumerate(notes):
    out.append(f'<text x="60" y="{LY + i*22}" font-size="{14 if i == 0 else 12}" '
               f'font-weight="{700 if i == 0 else 400}" fill="#222">{n}</text>')

W = int(OX + 79 * S)
H = int(LY + len(notes) * 22 + 20)
head = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="{FONT}">
<defs>
<pattern id="hatch" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
<rect width="10" height="10" fill="#f3f3f3"/><line x1="0" y1="0" x2="0" y2="10" stroke="#bbb" stroke-width="2"/></pattern>
<marker id="tick" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="8" markerHeight="8" orient="auto">
<line x1="5" y1="0" x2="5" y2="10" stroke="#c0392b" stroke-width="2"/></marker>
</defs>
<rect width="100%" height="100%" fill="#fff"/>
<text x="60" y="40" font-size="22" font-weight="700" fill="#222">实验室二维平面图（按现场照片修正版）</text>
<text x="60" y="66" font-size="12" fill="#666">北 ↑（上方为煤渣砖外墙一侧）· 单位：英尺/英寸</text>
'''
with open(__file__.replace("make_plan.py", "lab_floorplan.svg"), "w") as f:
    f.write(head + "\n".join(out) + "\n</svg>\n")
print(W, H)
