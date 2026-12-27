#!/usr/bin/env python3
"""Draw the application mark and render every icon and preview image from it.

One SVG is the master; everything else — favicons, the touch icon, the PWA
icons, the maskable variant, the social preview — is rendered from it so they
cannot drift apart. Run after changing the mark:

    python tools/make_icons.py
"""

from __future__ import annotations

import io
from pathlib import Path

import cairosvg
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
ASSETS = ROOT / "assets"
DOCS = ROOT / "docs"

BG = "#0e1116"
TEAL = "#45c8bf"
VIOLET = "#9b8cf0"
WARM = "#f2a35c"
INK = "#e8edf4"
DIM = "#8a97a8"

# Two overlapping volumes with the overlap lit up, and the desirability
# trapezoid underneath: the whole tool in one mark. It survives down to 16px
# because it is three strokes and a fill.
MARK = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512" width="512" height="512">
  <defs>
    <clipPath id="left"><circle cx="202" cy="200" r="116"/></clipPath>
  </defs>
  {background}
  <g clip-path="url(#left)">
    <circle cx="310" cy="200" r="116" fill="{teal}" opacity="0.5"/>
  </g>
  <circle cx="202" cy="200" r="116" fill="none" stroke="{teal}" stroke-width="22"/>
  <circle cx="310" cy="200" r="116" fill="none" stroke="{violet}" stroke-width="22"/>
  <path d="M70 436 L146 390 L366 390 L442 436" fill="none" stroke="{warm}"
        stroke-width="24" stroke-linecap="round" stroke-linejoin="round"/>
</svg>"""

# Below about 48px the trapezoid and the circles bleed into each other, so the
# small sizes get the overlap alone, drawn bigger and heavier.
MARK_SMALL = """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512" width="512" height="512">
  <defs>
    <clipPath id="lsmall"><circle cx="186" cy="256" r="150"/></clipPath>
  </defs>
  {background}
  <g clip-path="url(#lsmall)">
    <circle cx="326" cy="256" r="150" fill="{teal}" opacity="0.55"/>
  </g>
  <circle cx="186" cy="256" r="150" fill="none" stroke="{teal}" stroke-width="34"/>
  <circle cx="326" cy="256" r="150" fill="none" stroke="{violet}" stroke-width="34"/>
</svg>"""

TILE = '<rect width="512" height="512" rx="104" fill="{bg}"/>'
FULL = '<rect width="512" height="512" fill="{bg}"/>'


def mark_svg(background: str, small: bool = False) -> str:
    template = MARK_SMALL if small else MARK
    return template.format(background=background, teal=TEAL, violet=VIOLET, warm=WARM)


def render(svg: str, size: int) -> Image.Image:
    png = cairosvg.svg2png(bytestring=svg.encode(), output_width=size, output_height=size)
    return Image.open(io.BytesIO(png)).convert("RGBA")


def font(size: int, bold: bool = False):
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans%s.ttf" % ("-Bold" if bold else ""),
        "/usr/share/fonts/truetype/liberation/LiberationSans%s.ttf"
        % ("-Bold" if bold else "-Regular"),
    ]
    for path in candidates:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def social_card(screenshot: Path | None) -> Image.Image:
    """1200x630 link preview: the pitch on the left, a panel of the real
    interface on the right."""
    W, H = 1200, 630
    card = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(card)

    if screenshot and screenshot.exists():
        shot = Image.open(screenshot).convert("RGB")
        # the working area, not the settings rail: viewer plus the hit cards
        crop = shot.crop((int(shot.width * 0.30), 0, shot.width, int(shot.height * 0.70)))
        panel_w, panel_h = 548, 462
        ratio = max(panel_w / crop.width, panel_h / crop.height)
        crop = crop.resize((int(crop.width * ratio), int(crop.height * ratio)), Image.LANCZOS)
        crop = crop.crop((0, 0, panel_w, panel_h))

        # rounded corners so it reads as a panel rather than a torn screenshot
        mask = Image.new("L", (panel_w, panel_h), 0)
        ImageDraw.Draw(mask).rounded_rectangle([0, 0, panel_w - 1, panel_h - 1], 14, fill=255)
        # and a soft fade out at the bottom edge
        for y in range(90):
            alpha = int(255 * (y / 90))
            ImageDraw.Draw(mask).line([(0, panel_h - 1 - y), (panel_w, panel_h - 1 - y)],
                                      fill=min(alpha, 255))
        px, py = W - panel_w - 52, 84
        card.paste(crop, (px, py), mask)
        draw.rounded_rectangle([px, py, px + panel_w - 1, py + panel_h - 1], 14,
                               outline="#2b3542", width=1)

    logo = render(mark_svg(""), 92)
    card.paste(logo, (64, 70), logo)

    draw.text((176, 78), "Shape & Profile", font=font(46, True), fill=INK)
    draw.text((178, 134), "3D similarity + property profile", font=font(25), fill=TEAL)

    for i, line in enumerate([
        "Overlay a compound library on a query",
        "in 3D — Gaussian shape and pharmacophore —",
        "and rank the hits on an editable",
        "property profile.",
    ]):
        draw.text((66, 232 + i * 40), line, font=font(27), fill=INK)

    draw.text((66, 420), "Runs entirely in the browser.", font=font(24), fill=DIM)
    draw.text((66, 452), "Nothing is uploaded.", font=font(24), fill=DIM)
    draw.line([(66, 508), (520, 508)], fill="#2b3542", width=2)
    draw.text((66, 528), "RDKit · OpenChemLib · 3Dmol.js", font=font(20), fill=DIM)
    draw.text((66, 562), "nathbroon.github.io/shape-profile", font=font(20), fill=TEAL)
    return card


def main() -> int:
    ASSETS.mkdir(exist_ok=True)
    DOCS.mkdir(exist_ok=True)

    tile = mark_svg(TILE.format(bg=BG))
    bare = mark_svg("")
    (ASSETS / "logo.svg").write_text(bare)
    (ASSETS / "icon.svg").write_text(tile)
    (ASSETS / "logo-small.svg").write_text(mark_svg("", small=True))

    small_tile = mark_svg(TILE.format(bg=BG), small=True)
    for size in (16, 32):
        render(small_tile, size).save(ASSETS / f"icon-{size}.png")
    for size in (48, 180, 192, 256, 512):
        render(tile, size).save(ASSETS / f"icon-{size}.png")

    # maskable: the safe zone is the middle 80%, so shrink the mark inside a
    # full-bleed tile or Android will crop the circles
    masked = Image.new("RGBA", (512, 512), BG)
    inner = render(bare, 384)
    masked.paste(inner, (64, 64), inner)
    masked.save(ASSETS / "icon-maskable-512.png")

    ico = [render(small_tile, 16), render(small_tile, 32), render(tile, 48)]
    ico[0].save(ROOT / "favicon.ico", sizes=[(16, 16), (32, 32), (48, 48)],
                append_images=ico[1:])

    card = social_card(DOCS / "web-hits.png")
    card.save(ASSETS / "og-image.png")

    written = sorted(p.name for p in ASSETS.iterdir())
    print("assets/:", ", ".join(written))
    print("favicon.ico written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
