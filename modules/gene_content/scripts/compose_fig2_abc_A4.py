#!/usr/bin/env python3
"""Compose manuscript Fig2 on portrait A4:

  a  accessory-gene PCoA (+ genus density + source PC2 boxes + R²)
  b  tip-up AAI triangle (upper part of Fig2c draft)
  c  pathway-component PAV (lower part of Fig2c draft)

Fig2c is placed as one continuous page (no mid-figure clip), so genus
labels are not bisected and no artificial white gap appears between b/c.
"""
from __future__ import annotations

from pathlib import Path

import pymupdf

REPRO = Path(__file__).resolve().parents[1]
FIGS = REPRO / "figures"
SRC_A = FIGS / "Fig2_PCoA_style_Nature_preview.pdf"
SRC_BC = FIGS / "Fig2c_aai_triangle_pav_draft.pdf"
OUT_PDF = FIGS / "Fig2_A4.pdf"
OUT_PNG = FIGS / "Fig2_A4.png"
OUT_PDF2 = FIGS / "Fig2_A4_copy.pdf"
OUT_MAIN = FIGS / "Fig2_A4_main_copy.pdf"


def fit(src_w: float, src_h: float, max_w: float, max_h: float) -> tuple[float, float, float]:
    s = min(max_w / src_w, max_h / src_h)
    return s, src_w * s, src_h * s


def place(page, src_doc, slot: pymupdf.Rect, clip: pymupdf.Rect | None = None, valign: str = "center"):
    clip = clip or src_doc[0].rect
    _, dw, dh = fit(clip.width, clip.height, slot.width, slot.height)
    x0 = slot.x0 + (slot.width - dw) / 2
    if valign == "top":
        y0 = slot.y0
    elif valign == "bottom":
        y0 = slot.y1 - dh
    else:
        y0 = slot.y0 + (slot.height - dh) / 2
    page.show_pdf_page(pymupdf.Rect(x0, y0, x0 + dw, y0 + dh), src_doc, 0, clip=clip)
    return x0, y0, dw, dh


def main() -> None:
    for p in (SRC_A, SRC_BC):
        if not p.exists():
            raise SystemExit(f"missing {p}")

    a = pymupdf.open(SRC_A)
    bc = pymupdf.open(SRC_BC)

    page_w, page_h = pymupdf.paper_size("a4")
    mx, my = 10.0, 8.0
    gap_y = 5.0
    content_w = page_w - 2 * mx
    content_h = page_h - 2 * my

    # Smaller centered a; larger bc; a/b/c letters share one left x
    top_h = content_h * 0.28
    bot_h = content_h - gap_y - top_h
    a_slot_w = content_w * 0.86

    out = pymupdf.open()
    page = out.new_page(width=page_w, height=page_h)

    a_x0 = mx + (content_w - a_slot_w) / 2
    ax0, ay0, aw, ah = place(
        page, a, pymupdf.Rect(a_x0, my, a_x0 + a_slot_w, my + top_h)
    )
    bot_y = my + top_h + gap_y
    bx0, by0, bw, bh = place(
        page,
        bc,
        pymupdf.Rect(mx, bot_y, mx + content_w, bot_y + bot_h),
        valign="top",
    )

    ink = (0.13, 0.13, 0.13)
    letter_x = mx + 1.0  # a/b/c left-aligned
    cy_letter = by0 + bh * 0.58
    for y in (ay0 + 2, by0 + 2, cy_letter):
        page.draw_rect(
            pymupdf.Rect(letter_x, y, letter_x + 14, y + 14), color=None, fill=(1, 1, 1)
        )
    page.insert_text(
        pymupdf.Point(letter_x + 1, ay0 + 12), "a", fontname="hebo", fontsize=12, color=ink
    )
    page.insert_text(
        pymupdf.Point(letter_x + 1, by0 + 12), "b", fontname="hebo", fontsize=12, color=ink
    )
    page.insert_text(
        pymupdf.Point(letter_x + 1, cy_letter + 10), "c", fontname="hebo", fontsize=12, color=ink
    )

    OUT_PDF.parent.mkdir(parents=True, exist_ok=True)
    for dest in (OUT_PDF, OUT_PDF2, OUT_MAIN):
        dest.parent.mkdir(parents=True, exist_ok=True)
        out.save(dest, garbage=4, deflate=True)
    pix = page.get_pixmap(matrix=pymupdf.Matrix(2.0, 2.0), alpha=False)
    pix.save(OUT_PNG)
    print(
        f"A4 {page_w:.0f}x{page_h:.0f}; "
        f"a {aw:.0f}x{ah:.0f}; bc {bw:.0f}x{bh:.0f}"
    )
    print(OUT_PDF)
    a.close()
    bc.close()
    out.close()


if __name__ == "__main__":
    main()
