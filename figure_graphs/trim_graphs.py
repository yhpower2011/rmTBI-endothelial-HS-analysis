"""Crop the dead margin off the graph PDFs.

matplotlib reserves room at the top of every panel for a significance bracket
and at the right for the last tick label, and on most panels that room is never
used. The layout engine sizes a block from the page box, so the panel letter sat
up to 10 mm above anything the reader can see, and letters in one row did not
line up with each other.

The crop is computed per graph CLASS (panels sharing a page size) and uses the
smallest inset any member of that class has, so panels of a class keep the
shared axis geometry they were drawn with. Re-running is safe: once a class is
cropped its minimum inset is the pad, so the second pass takes nothing.
"""
import collections, glob, os, sys
import fitz

MM = 72 / 25.4
PAD = 0.3          # mm of air left on every side


def ink(page):
    r = fitz.Rect()
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                if s["text"].strip():
                    r |= fitz.Rect(s["bbox"])
    for d in page.get_drawings():
        r |= d["rect"]
    for im in page.get_images(full=True):
        try:
            for rr in page.get_image_rects(im[0]):
                r |= rr
        except Exception:
            pass
    return r


def main(outdir="nc_graphs"):
    files = [f for f in sorted(glob.glob(os.path.join(outdir, "*.pdf")))
             if not os.path.basename(f).startswith("._")]
    meas, cls = {}, collections.defaultdict(list)
    for f in files:
        d = fitz.open(f); pg = d[0]; r = ink(pg); box = pg.rect
        d.close()
        if r.is_empty:
            continue
        meas[f] = (r, box)
        cls[(round(box.width, 1), round(box.height, 1))].append(f)

    n = 0
    for key, group in cls.items():
        L = min(meas[f][0].x0 - meas[f][1].x0 for f in group)
        T = min(meas[f][0].y0 - meas[f][1].y0 for f in group)
        R = min(meas[f][1].x1 - meas[f][0].x1 for f in group)
        B = min(meas[f][1].y1 - meas[f][0].y1 for f in group)
        L, T, R, B = (max(0.0, v - PAD * MM) for v in (L, T, R, B))
        if max(L, T, R, B) < 0.5:
            continue
        for f in group:
            src = fitz.open(f); b = src[0].rect
            clip = fitz.Rect(b.x0 + L, b.y0 + T, b.x1 - R, b.y1 - B)
            # Re-page rather than set a CropBox: Illustrator places a PDF by its
            # MediaBox, so a CropBox alone is ignored and the art is squeezed
            # into a box sized for the crop. show_pdf_page keeps it vector.
            out = fitz.open()
            pg = out.new_page(width=clip.width, height=clip.height)
            pg.show_pdf_page(pg.rect, src, 0, clip=clip)
            out.save(f + ".tmp", garbage=3, deflate=True)
            out.close(); src.close()
            os.replace(f + ".tmp", f)
            n += 1
        print(f"  {key[0]:5.1f} x {key[1]:5.1f} mm  n={len(group):2d}  "
              f"cropped L{L/MM:.1f} T{T/MM:.1f} R{R/MM:.1f} B{B/MM:.1f} mm")
    print(f"trimmed {n} graph PDFs")


if __name__ == "__main__":
    main(*sys.argv[1:])
