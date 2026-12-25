"""Generate the ASCII SKÅL logo (horn + title) used by the GUI splash screen and the terminal banner.

    python tools/make_ascii_logo.py

Writes gui/skal_studio_qt/splash.txt (high resolution, ~200 columns) and src/skal_banner.f90 (~96 columns,
printed by `skal` when its output is a terminal). Needs Pillow and numpy; the generated files are committed,
so this only has to be rerun when the logo changes. The horn is docs/logo/skal_horn_natural.png."""
import os, glob
import numpy as np
from PIL import Image, ImageDraw, ImageFont, ImageFilter, ImageOps

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HORN = os.path.join(ROOT, "docs", "logo", "skal_horn_natural.png")
RAMP = " .:-=+*#%@"
SUB = "S L A T E R - K O S T E R   A T O M I S T I C   L I B R A R Y"
FONTS = ["/usr/share/fonts/truetype/freefont/FreeSerifBold.ttf", "/Library/Fonts/Georgia Bold.ttf",
         "/System/Library/Fonts/Supplemental/Georgia Bold.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf"]


def horn_image(dark=False):
    im = Image.open(HORN).convert("RGBA")
    a = np.array(im)[:, :, 3]
    rows = np.where(a.max(1) > 10)[0]
    r = a.max(1) > 10                                   # the horn and its shadow, not the title below
    gaps = [i for i in range(1, len(r)) if r[i - 1] and not r[i]]
    bottom = next((g for g in gaps if g > rows.min() + 0.25 * (rows.max() - rows.min()) and
                   not r[g:g + 60].any()), gaps[-1]) + 4
    cols = np.where(a[:bottom].max(0) > 10)[0]
    im = im.crop((cols.min() - 20, rows.min() - 20, cols.max() + 20, bottom))
    if dark:                                            # light parts of the horn -> dense characters
        g = np.asarray(im.convert("L"), float) / 255
        al = np.asarray(im)[:, :, 3] / 255
        ink = (0.15 + 0.85 * g) * al                    # dark interior still visible, background empty
        return Image.fromarray((255 * (1 - ink)).astype(np.uint8))
    bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
    bg.alpha_composite(im)
    return bg.convert("L")


def title_image(text="SKÅL", px=300, spacing=0.30):
    font = next((f for f in FONTS + glob.glob("/usr/share/fonts/**/*Serif*Bold*.ttf", recursive=True)
                 if os.path.exists(f)), None)
    f = ImageFont.truetype(font, px) if font else ImageFont.load_default()
    W, H = int(px * len(text) * (1 + spacing)) + px, int(px * 1.6)
    im = Image.new("L", (W, H), 255)
    d = ImageDraw.Draw(im)
    x = px // 2
    for ch in text:
        d.text((x, int(px * 0.25)), ch, font=f, fill=0)
        x += int(d.textlength(ch, font=f) + px * spacing)
    a = np.asarray(im)
    ys, xs = np.where(a.min(1) < 200)[0], np.where(a.min(0) < 200)[0]
    return im.crop((xs.min() - 10, ys.min() - 10, xs.max() + 10, ys.max() + 10))


def to_ascii(g, cols, aspect=0.54, gamma=1.15, edge=0.35, ramp=RAMP):
    """ink (darkness, plus some edge emphasis) -> characters; aspect = char width / line height"""
    w, h = g.size
    rows = max(1, int(round(cols * h / w * aspect)))
    s = g.resize((cols * 4, rows * 4), Image.LANCZOS)
    e = ImageOps.expand(s, 8, fill=255).filter(ImageFilter.FIND_EDGES).crop((8, 8, 8 + cols * 4, 8 + rows * 4))
    ink = 1 - np.asarray(s, float) / 255 + edge * np.asarray(e, float) / 255
    ink = np.clip(ink, 0, 1).reshape(rows, 4, cols, 4).mean(axis=(1, 3)) ** gamma
    n = len(ramp) - 1
    lines = ["".join(ramp[int(round(v * n))] for v in row).rstrip() for row in ink]
    while lines and not lines[0].strip():
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    return lines


BLOCK = ["                     ▄▀▀▄",
         "                     ▀▄▄▀",
         "███████╗ ██╗  ██╗   █████╗   ██╗",
         "██╔════╝ ██║ ██╔╝  ██╔══██╗  ██║",
         "███████╗ █████╔╝   ███████║  ██║",
         "╚════██║ ██╔═██╗   ██╔══██║  ██║",
         "███████║ ██║  ██╗  ██║  ██║  ███████╗",
         "╚══════╝ ╚═╝  ╚═╝  ╚═╝  ╚═╝  ╚══════╝"]


def logo(cols, dark=True, block_title=False):
    horn = to_ascii(horn_image(dark), cols, edge=0.2 if dark else 0.35, gamma=1.0 if dark else 1.15)
    title = BLOCK if block_title else to_ascii(title_image(), max(30, int(cols * 0.42)), gamma=1.0, edge=0.0)
    width = max(len(l) for l in horn)
    def center(ls):
        w = max(len(l) for l in ls)
        return [" " * ((width - w) // 2) + l for l in ls]
    return horn + [""] + center(title) + [""] + center([SUB])


def header(horn_cols=58):
    """small horn next to the block-letter SKÅL: the strip at the top of the SKAL Studio window"""
    horn = to_ascii(horn_image(True), horn_cols, edge=0.2, gamma=1.0)
    rows = max(len(horn), len(BLOCK))
    horn = [""] * ((rows - len(horn)) // 2) + horn
    horn += [""] * (rows - len(horn))
    block = [""] * ((rows - len(BLOCK)) // 2) + BLOCK
    block += [""] * (rows - len(block))
    w = max(len(l) for l in horn) + 4
    return [h.ljust(w) + "\t" + b for h, b in zip(horn, block)]


def sidebar(horn_cols=64):
    """horn for the left panel of SKAL Studio (the block-letter SKÅL goes below it, in the app)"""
    return to_ascii(horn_image(True), horn_cols, edge=0.2, gamma=1.0)


if __name__ == "__main__":
    with open(os.path.join(ROOT, "gui", "skal_studio_qt", "sidebar.txt"), "w") as f:
        f.write("\n".join(sidebar()) + "\n")
    big = logo(200)
    with open(os.path.join(ROOT, "gui", "skal_studio_qt", "splash.txt"), "w") as f:
        f.write("\n".join(big) + "\n")
    small = logo(96, block_title=True)                 # crisp block letters for the terminal (UTF-8)
    L = ["!> Generated by tools/make_ascii_logo.py: the ASCII SKAL logo printed when the output is a terminal.",
         "module skal_banner", "  implicit none", "  private", "  public :: banner_lines", "",
         f"  character(len={max(len(l.encode()) for l in small)}), parameter :: banner_lines({len(small)}) = [ &"]
    nb = max(len(l.encode()) for l in small)          # Fortran lengths count bytes (UTF-8 box characters)
    for i, l in enumerate(small):
        s = (l + " " * (nb - len(l.encode()))).replace("'", "''")
        L.append(f"    '{s}'" + (", &" if i < len(small) - 1 else "]"))
    L += ["end module skal_banner", ""]
    with open(os.path.join(ROOT, "src", "skal_banner.f90"), "w") as f:
        f.write("\n".join(L))
    print(f"splash.txt: {len(big)} lines x {max(map(len, big))}; skal_banner.f90: {len(small)} lines x {max(map(len, small))}")
