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

# Key x-positions (ft).  A south wall: door-B corner (20.05) -> east wall = 25'8".
# A east wall is the same single wall as E's west wall (no gap between A and E).
XE = 20.05 + 25 + 8 / 12          # A east wall = E west wall  (45.72)
XW = 40.0                         # WC-2 west wall (not measured; eyewash ~2.4' west of it)
EW = 10 + 4 / 12                  # E width 10'4"
XR = XE + EW                      # building east edge
XD = XE - (16 + 4 / 12)           # corridor D west end (16'4")
D = XE - 64.1                     # shift applied to E / WC-1 items of the previous version

poly([(-3, 0), (0, 0), (0, 18.15), (-3, 18.15)], fill=HATCH, sw=0)                    # NW unknown
poly([(20.05, 19.67), (XD, 19.67), (XD, 24.2), (20.05, 24.2)], fill=HATCH, sw=0)      # south unknown

poly([(0, 0), (13.55, 0), (13.55, 13.5), (0, 13.5)], fill=C_FILL)                      # C
poly([(13.55, 0), (XW, 0), (XW, 4.92), (XE, 4.92), (XE, 19.67), (20.05, 19.67),
      (20.05, 13.5), (13.55, 13.5)], fill=A_FILL)                                      # A
poly([(0, 13.5), (20.05, 13.5), (20.05, 22.42), (13.97, 22.42), (13.97, 23.4), (3.3, 23.4),
      (3.3, 18.15), (0, 18.15)], fill=B_FILL)                                          # B (+ alcove)
poly([(0, 13.5), (3.3, 13.5), (3.3, 18.15), (0, 18.15)], fill="#cfe3dc", sw=0)         # alcove tint
line(3.3, 13.5, 3.3, 18.15, stroke="#7a8b85", sw=1.2, dash="5 4")
poly([(-3, 18.15), (3.3, 18.15), (3.3, 23.4), (-3, 23.4)], fill="#ececec")             # vestibule
poly([(XW, 0), (XE, 0), (XE, 4.92), (XW, 4.92)], fill="#e6e6e6")                     # WC-2
poly([(XE, 0), (XR, 0), (XR, 7.0), (XE, 7.0)], fill="#e6e6e6")                         # WC-1
poly([(XD, 19.67), (XE, 19.67), (XE, 24.2), (XD, 24.2)], fill="#e9e9e9")               # D corridor
poly([(XE, 7.0), (XR, 7.0), (XR, 24.2), (XE, 24.2)], fill="#fbefd6")                   # E
# building outline
poly([(-3, 0), (XR, 0), (XR, 24.2), (20.05, 24.2), (20.05, 22.42), (13.97, 22.42),
      (13.97, 23.4), (-3, 23.4)], sw=7)

# ------------------------------------------------------------- C  细胞间
# north bench
rect(0, 0, 5.75, 2.5, fill="#f4f4f4", stroke="#666")
item(0.1, 0.3, 1.4, 1.6, "Inverted\nscope", fill="#fff", size=8)
item(1.6, 0.3, 1.4, 1.6, "Mini\ncentrif.", fill="#fff", size=8)
item(3.15, 0.3, 2.3, 1.55, "Sink", fill="#d6ebf7", size=10)
rect(3.0, 0.05, 2.65, 0.25, fill="#333", stroke="#333", rx=0)   # pegboard on wall
text(2.9, 2.15, "base cab. 4'4\"", size=8.5, fill="#666")
# hood
rect(5.75, 0, 3.92, 2.75, fill="#fff3b0", stroke="#8a7a00", sw=2)
text(7.71, 0.75, "C04 Fume Hood", size=9.5, weight=700)
text(7.71, 1.75, "3'11\" LAB DESIGN\nbelow: flamm. +\nstorage cab.", size=7, fill="#6b5d00")
# freeze dryer cabinet
item(9.72, 0, 2.11, 2.5, "C08\nFreeze\ndryer", fill="#fbf6ea", size=9)
circle(12.85, 0.55, 0.42, "#7d8793", label=None)
text(12.75, 1.5, "Gas cyl.\n(chain)", size=7)
# west wall
circle(0.55, 3.55, 0.45, "#7d8793")
text(1.75, 3.55, "CO₂ cylinder", size=8.5, anchor="start")
item(0, 5.375, 2.3, 2.17, "C07\nRADOBIO\nCO₂ incub.", fill="#fff", size=8.5, stroke="#23408e")
circle(0.85, 10.6, 0.75, "#e74c3c")
text(0.85, 10.6, "Bio\nhaz", size=8, fill="#fff", weight=700)
item(0, 11.54, 3.2, 1.96, "Counter\npower/small\ninstr.", fill="#f4f4f4", size=8.5)
# south wall
item(3.6, 10.85, 4.2, 2.65, "C01 BSC\nLabconco\nPurifier Logic+", fill="#fff", size=9.5,
     stroke="#23408e", weight=600)
rect(8.0, 11.46, 5.55, 2.04, fill="#f4f4f4", stroke="#666")
text(10.75, 12.48, "C02/C03\npH meter · plate reader · PC", size=8.5)
# east wall
item(11.55, 9.27, 2.0, 1.75, "Fridge\n21\"", fill="#e7e9ec", size=8.5)
item(11.2, 6.6, 2.35, 2.67, "Floor\ncentrifuge\n(Thermo)", fill="#fff", size=8.5)
rect(5.7, 3.1, 1.0, 1.0, fill="#efe6d2", stroke="#999", dash="3 2")
text(6.2, 3.6, "Trash", size=7.5)
text(6.6, 7.3, "C  Cell Culture Room", size=17, weight=700, fill="#0d4f4a")
text(6.6, 8.35, "(cell culture / fume hood)", size=10.5, fill="#0d4f4a")
# door C (east wall, hinge north, swings into C)
door((13.55, 3.4), (13.55, 6.4), (10.55, 3.4))
text(14.3, 4.9, "Door C", size=10, anchor="start", weight=700)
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
text(9.0, 17.6, "B  Cell Work Area", size=17, weight=700, fill="#0d4f4a")
line(3.6, 23.4, 7.0, 23.4, stroke="#7fc4e8", sw=6)        # window
text(5.3, 25.35, "Window / curtain", size=10)
item(7.05, 20.85, 4.25, 2.55, "B01 BSC\nLabconco Logic+ (A2)", fill="#fff", size=9.5,
     stroke="#23408e", weight=600)
item(11.4, 20.95, 2.5, 2.2, "B02\nThermo\nincubator", fill="#fff", size=9)
rect(13.97, 20.4, 6.08, 2.02, fill="#f4f4f4", stroke="#666")
rect(18.0, 17.5, 2.05, 2.9, fill="#f4f4f4", stroke="#666")
item(18.35, 18.0, 1.4, 1.3, "Sink", fill="#d6ebf7", size=8.5)
text(16.2, 21.4, "L-shaped counter", size=9.5)
item(8.6, 13.5, 2.8, 2.7, "B03 upright\nULT freezer\n(blue panel)", fill="#fff", size=9, stroke="#23408e")
circle(18.9, 15.3, 0.6, "#e74c3c"); text(18.9, 15.3, "Bio\nhaz", size=7, fill="#fff", weight=700)
rect(17.2, 14.75, 1.0, 1.0, fill="#efe6d2", stroke="#999"); text(17.7, 15.25, "Trash", size=7.5)
# alcove
item(0.2, 13.75, 2.45, 2.2, "B04\nRADOBIO\n(2nd unit)", fill="#fff", size=8.5, stroke="#23408e")
rect(0.2, 17.65, 2.3, 0.35, fill="#888", stroke="#555", rx=1)
text(1.6, 17.2, "Elec. panel", size=8.5)
text(1.65, 16.55, "Alcove", size=9, fill="#456")
# doors
door((20.05, 17.1), (20.05, 14.1), (23.05, 17.1))                 # door B swings into A
text(23.4, 14.5, "Door B (EXIT)", size=9.5, anchor="start", weight=700)
door((3.3, 22.6), (3.3, 19.6), (0.3, 22.6))                       # B -> vestibule, swings into vestibule
text(5.2, 19.0, "EXIT (→ vestibule)", size=9, anchor="start", weight=700)
# B dims
dim(3.3, 23.4, 13.97, 23.4, "10'8\"", off=0.75)
dim(13.97, 22.42, 20.05, 22.42, "6'1\"", off=0.75, size=10)
dim(20.05, 13.5, 20.05, 22.42, "8'11\"", off=-1.55, size=10)
dim(3.3, 18.15, 3.3, 23.4, "5'3\"", off=-0.5, size=10)

# vestibule
text(0.15, 20.35, "Vestibule", size=10.5, weight=700)
text(0.15, 21.05, "(alarm panel / fire pull)", size=7.5, fill="#555")
door((-3, 22.4), (-3, 19.4), (-6, 22.4))
text(-3.7, 18.8, "Exterior\ndoor\n(EXIT)", size=10, anchor="end", weight=700)

# ------------------------------------------------------------- A 主实验室
# north wall (west -> east): ~2' | upper cabinets 11'5" | 10'7" (rack/sink/first aid) | eyewash
NC0 = 13.55 + 2.0                  # start of the 11'5" upper-cabinet run (~2' from C/A corner, estimated)
NC1 = NC0 + 11 + 5 / 12            # end of cabinets / start of 10'7"
NEW = NC1 + 10 + 7 / 12            # eyewash pole
rect(13.55, 0, NEW - 13.55 - 0.3, 2.5, fill="#f4f4f4", stroke="#666")
rect(NC0, 0.08, NC1 - NC0, 1.2, fill="none", stroke="#7a7a7a", dash="6 4")
text((NC0 + NC1) / 2, 0.7, "Open wall cabinets (4 units) = 11'5\"", size=9.5, fill="#555")
text((NC0 + NC1) / 2, 1.85, "BioTek reader · balance · vortex · gel · small instr.", size=9.5)
rect(NC1 + 5.6, 0.05, 2.6, 0.25, fill="#333", stroke="#333", rx=0)
text(NC1 + 6.9, 0.9, "Drying rack", size=8.5)
item(NC1 + 5.8, 1.05, 2.2, 1.3, "Sink", fill="#d6ebf7", size=9.5)
item(NEW - 1.95, 0.4, 1.5, 1.2, "First\naid", fill="#fff", size=8)
circle(NEW + 0.2, 1.2, 0.72, "#ffd9b3", stroke="#e67e22")
text(NEW + 0.2, 1.2, "Eye-\nwash", size=7)
circle(NEW + 0.3, 3.3, 0.3, "#888")
text(NEW + 0.7, 3.3, "Drain", size=7, anchor="start")
circle(XW - 0.75, 1.5, 0.6, "#e74c3c"); text(XW - 0.75, 1.5, "Bio\nhaz", size=7, fill="#fff", weight=700)
door((XW, 0.6), (XW, 3.6), (XW - 3.0, 0.6))                        # WC-2 door swings into A
dim(NC0, 2.5, NC1, 2.5, "11'5\"", off=0.55)
dim(NC1, 2.5, NEW, 2.5, "10'7\"", off=0.55)
dim(NC0, 2.5, NEW, 2.5, "22'0\" = 11'5\" + 10'7\"", off=1.45, size=10)
dim(13.55, 2.5, NC0, 2.5, "≈2'", off=0.55, size=9, color="#888")

text(26.2, 6.0, "A  Main Lab", size=18, weight=700, fill="#0b4a63")
IX = XE - 12.0                      # island west end (12' long, east end against wall)
item(IX, 8.67, 12.0, 5.66, "", fill="#f0f0f0", stroke="#555")
line(IX, 11.5, XE, 11.5, stroke="#999", sw=1, dash="5 4")
text(IX + 5.6, 12.3, "Central island bench 12' × 5'8\"\n(east end against wall)", size=10, weight=600)
item(XE - 3.4, 12.2, 1.55, 1.45, "Sink", fill="#d6ebf7", size=8)
rect(XE - 4.3, 9.0, 2.9, 1.3, fill="#fff", stroke="#777", dash="4 3"); text(XE - 2.85, 9.65, "A05 benchtop centrif.", size=8)
item(XE - 3.4, 5.3, 2.4, 2.9, "Floor\ncentrifuge\n(TBC)", fill="#fff", size=8, dash="4 3")
item(IX - 1.9, 9.1, 1.5, 4.8, "Mobile\nbench", fill="#fff", size=8.5, dash="4 3")
rect(IX - 2.6, 7.4, 0.95, 0.95, fill="#efe6d2", stroke="#999"); text(IX - 2.12, 7.87, "Trash", size=7)
circle(IX - 0.9, 7.9, 0.5, "#e74c3c"); text(IX - 0.9, 7.9, "Bio\nhaz", size=6.5, fill="#fff", weight=700)
circle(XE - 0.4, 17.3, 0.35, "#e74c3c"); text(XE - 0.95, 17.3, "Fire ext.", size=8, anchor="end")
dim(IX + 1.3, 14.33, IX + 1.3, 19.67, "5'4\"", off=0.0, size=10)
dim(XE, 4.92, XE, 19.67, "14'9\"", off=0.55, size=10)
# west part of A
item(14.85, 11.0, 2.2, 2.3, "A03\nAutoclave", fill="#fff", size=9)
item(14.85, 6.9, 3.4, 3.8, "Supply boxes\n/ cart", fill="#fdf3dc", size=9, dash="4 3")
item(22.0, 16.5, 2.46, 3.17, "A02\nAmerigo\n-26°C", fill="#fff", size=8.5)
item(24.6, 16.95, 2.8, 2.72, "A01\nCryoPro\n-80°C", fill="#fff", size=8.5)
dim(13.55, 13.5, 20.05, 13.5, "6'6\"", off=0.55, size=10)
dim(20.05, 13.5, 20.05, 19.67, "6'2\"", off=-0.6, size=10)
# door D on south wall (swings into corridor), 6'6" from its east jamb to the SE corner
DD = XE - 6.5
door((DD - 3.0, 19.67), (DD, 19.67), (DD - 3.0, 22.67))
text(DD - 3.0, 18.95, "Door D", size=9.5, weight=700, anchor="start")
dim(DD, 19.67, XE, 19.67, "6'6\"", off=-0.55, size=10)
dim(20.05, 24.2, XE, 24.2, "25'8\" (A south wall: Door B corner → east wall)", off=1.15)

# ------------------------------------------------------------- WC / D / E
text((XW + XE) / 2, 1.6, "WC-2", size=11, weight=700)
item(XE - 2.2, 3.0, 1.4, 1.4, "Toilet", fill="#fff", size=8)
# WC-1: 6'11" (E-W) x 7'2" (N-S), at the east end; strip west of it not photographed
W1 = XR - (6 + 11 / 12)
poly([(XE, 0), (W1, 0), (W1, 7.0), (XE, 7.0)], fill=HATCH, sw=1.5)
line(W1, 0, W1, 7.0, sw=4)
text((XE + W1) / 2, 3.5, "Not\nsurveyed", size=8, fill="#666")
text(W1 + 4.4, 2.7, "WC-1\n(accessible)", size=9.5, weight=700)
item(W1 + 0.4, 1.6, 1.6, 2.3, "Toilet", fill="#fff", size=8.5)
line(W1 + 2.2, 0.25, W1 + 4.6, 0.25, stroke="#777", sw=3)       # grab bar
text(W1 + 3.4, 0.75, "Grab bar", size=7.5, fill="#555")
item(W1 + 0.15, 4.3, 1.5, 1.9, "Sink\n+mirror", fill="#d6ebf7", size=7.5)
text(XR - 0.9, 2.0, "Mops", size=7.5, fill="#555")
dim(W1, 0, XR, 0, "6'11\"", off=-0.75, size=10)
dim(XR, 0, XR, 7.0, "7'2\"", off=-0.75, size=10)
# E <-> corridor: door with electronic lock, hinged at the SW corner, swings into E onto the south wall
door((XE, 23.85), (XE, 20.85), (XE + 3.0, 23.85))
text(XD + 3.7, 22.0, "D  Corridor\n(CMU walls, sticky mat)", size=9.5, weight=700)
rect(XD, 20.2, 0.9, 3.2, fill="#ddd", stroke="#888", dash="3 2")
text(XD + 1.1, 20.9, "Wall cab.", size=8, anchor="start", fill="#555")
dim(XD, 24.2, XE, 24.2, "16'4\"", off=-0.55)

text(XE + 4.0, 18.9, "E  Office /\nBreak Room", size=12.5, weight=700, fill="#7a5200")
door((XR - 0.3, 7.0), (XR - 3.1, 7.0), (XR - 0.3, 4.2))          # WC-1 door (NE corner), swings into WC-1
text(XR - 1.7, 7.55, "WC door", size=8, weight=700)
item(XR - 5.2, 7.05, 1.8, 1.8, "Mini\nfridge", fill="#fff", size=8.5)
text(XE + 4.3, 7.5, "Thermostat", size=7.5, fill="#666")
item(XE + 2.6, 10.9, 3.8, 2.0, "Standing desk", fill="#f7f7f7", size=8.5)
item(XE + 1.0, 13.3, 4.8, 2.1, "Standing desk", fill="#f7f7f7", size=8.5)
item(XE + 3.0, 15.5, 1.3, 1.6, "Pedestal", fill="#fff", size=7.5)
circle(XE + 4.4, 10.1, 0.55, "#555", stroke="#333")
item(XE + 0.15, 17.4, 1.4, 1.4, "Otto-\nman", fill="#fff", size=7)
item(XR - 2.0, 12.2, 2.0, 8.6, "", fill="#f7f7f7")
text(XR - 1.0, 16.5, "Long table\nmicrowave\ncoffee", size=8.5)
line(XR, 8.6, XR, 20.0, stroke="#7fc4e8", sw=6)                   # east windows + curtains
text(XR + 0.5, 14.0, "Window / curtain", size=9, anchor="start")
circle(XR - 0.35, 21.2, 0.3, "#e74c3c")
text(XR - 0.9, 21.2, "Fire pull", size=7.5, anchor="end")
line(XE + 3.3, 24.2, XR - 0.4, 24.2, stroke="#7fc4e8", sw=6)        # south window + curtain
text(XE + 7.9, 23.55, "Window / curtain", size=8.5)
item(XE + 3.4, 22.7, 2.2, 1.3, "Water jugs", fill="#d6ebf7", size=8)
text(XE + 0.9, 20.6, "Keypad door\n(→ corridor D)", size=8.5, anchor="start", weight=700)
dim(XE, 7.0, XE, 24.2, "17'2\"", off=-0.55)
dim(XE, 24.2, XR, 24.2, "10'4\"", off=1.15)

W = int(OX + 64 * S)
H = int(OY + 24.2 * S + 85)
head = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="{FONT}">
<defs>
<pattern id="hatch" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
<rect width="10" height="10" fill="#f3f3f3"/><line x1="0" y1="0" x2="0" y2="10" stroke="#bbb" stroke-width="2"/></pattern>
<marker id="tick" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="8" markerHeight="8" orient="auto">
<line x1="5" y1="0" x2="5" y2="10" stroke="#c0392b" stroke-width="2"/></marker>
</defs>
<rect width="100%" height="100%" fill="#fff"/>
<text x="60" y="40" font-size="22" font-weight="700" fill="#222">Laboratory Floor Plan (field-verified)</text>
<text x="60" y="66" font-size="12" fill="#666">North ↑ · Units: feet / inches · red = measured, grey = estimated, dashed = position approximate, hatched = not surveyed</text>
'''
with open(__file__.replace("make_plan.py", "lab_floorplan.svg"), "w") as f:
    f.write(head + "\n".join(out) + "\n</svg>\n")
print(W, H)
