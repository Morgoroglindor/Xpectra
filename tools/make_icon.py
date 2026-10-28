"""Draws uvviewer.ico (the program / installer icon): an absorption band over a rainbow strip, on a rounded square.

    python tools\\make_icon.py          (writes uvviewer.ico next to the sources)
"""
import math
import os

from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ACCENT = (140, 33, 85)                                      # theme.py's accent #8C2155
SPECTRUM = [(120, 60, 200), (40, 90, 230), (0, 170, 200), (40, 180, 60), (240, 210, 30), (250, 130, 20), (220, 40, 40)]


def draw(size=256):
    s = size / 256
    im = Image.new('RGBA', (size, size), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    d.rounded_rectangle((8 * s, 8 * s, 248 * s, 248 * s), radius=48 * s, fill=ACCENT)
    x0, x1, yb = 40 * s, 216 * s, 200 * s
    n = len(SPECTRUM) - 1
    for i in range(int(x1 - x0)):                           # rainbow strip along the bottom
        f = i / (x1 - x0) * n
        a, b = SPECTRUM[int(f)], SPECTRUM[min(int(f) + 1, n)]
        c = tuple(int(a[k] + (b[k] - a[k]) * (f - int(f))) for k in range(3))
        d.line((x0 + i, yb, x0 + i, yb + 16 * s), fill=c)
    pts = []
    for i in range(101):                                    # two absorption bands
        t = i / 100
        y = 0.95 * math.exp(-((t - 0.35) / 0.12) ** 2) + 0.45 * math.exp(-((t - 0.75) / 0.09) ** 2) + 0.04
        pts.append((x0 + t * (x1 - x0), yb - 14 * s - y * 130 * s))
    d.line(pts, fill='white', width=max(1, int(13 * s)), joint='curve')
    return im


if __name__ == '__main__':
    out = os.path.join(HERE, 'uvviewer.ico')
    draw(256).save(out, sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
    print(out)
