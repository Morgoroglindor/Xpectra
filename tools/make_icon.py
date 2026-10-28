"""Draws spectraviewer.ico (the program / installer icon): an absorption band filled with the colour of each wavelength, on
a near-black rounded square (LC viewer's icon is white peaks on magenta; this one should not be mistaken for it).

    python tools\\make_icon.py          (writes spectraviewer.ico next to the sources)
"""
import math
import os

from PIL import Image, ImageDraw

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = 1024                                                    # drawn large and scaled down, for smooth edges
SPECTRUM = [(110, 40, 200), (40, 80, 235), (0, 175, 215), (40, 185, 70), (245, 215, 30), (250, 135, 20), (225, 35, 35)]
TOP, BOTTOM = (20, 26, 38), (10, 12, 18)                    # background gradient


def spectrum_colour(f):
    """Colour at f in 0..1 along violet -> red."""
    f = min(max(f, 0), 1) * (len(SPECTRUM) - 1)
    a, b = SPECTRUM[int(f)], SPECTRUM[min(int(f) + 1, len(SPECTRUM) - 1)]
    t = f - int(f)
    return tuple(int(a[k] + (b[k] - a[k]) * t) for k in range(3))


def draw(size=256):
    bg = Image.new('RGBA', (N, N))
    d = ImageDraw.Draw(bg)
    for y in range(N):
        t = y / N
        d.line((0, y, N, y), fill=tuple(int(TOP[k] + (BOTTOM[k] - TOP[k]) * t) for k in range(3)))
    x0, x1, yb = 130, N - 130, 820
    pts = []
    for i in range(301):                                    # two bands: a strong one and a smaller one
        t = i / 300
        y = 0.95 * math.exp(-((t - 0.30) / 0.17) ** 2) + 0.30 * math.exp(-((t - 0.78) / 0.10) ** 2) + 0.03
        pts.append((x0 + t * (x1 - x0), yb - y * 560))
    for (xa, ya), (xb, yb2) in zip(pts, pts[1:]):           # the area under the curve in the colour of its wavelength
        d.polygon([(xa, yb), (xa, ya), (xb, yb2), (xb, yb)], fill=spectrum_colour((xa - x0) / (x1 - x0)))
    d.line(pts, fill='white', width=26, joint='curve')
    d.line((x0 - 20, yb + 14, x1 + 20, yb + 14), fill='white', width=22)
    mask = Image.new('L', (N, N), 0)
    ImageDraw.Draw(mask).rounded_rectangle((32, 32, N - 32, N - 32), radius=200, fill=255)
    im = Image.new('RGBA', (N, N), (0, 0, 0, 0))
    im.paste(bg, (0, 0), mask)
    return im.resize((size, size), Image.LANCZOS)


if __name__ == '__main__':
    out = os.path.join(HERE, 'spectraviewer.ico')
    draw(256).save(out, sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
    print(out)
