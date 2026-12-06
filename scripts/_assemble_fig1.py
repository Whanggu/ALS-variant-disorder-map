"""Assemble the four Fig1 lollipop panels (a-d) into one 600-dpi page-height figure (results/Figure1.tif/.png/.pdf)."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
RES = Path(__file__).resolve().parents[1] / "results"
ims = [Image.open(RES / f"Fig1_lollipop_{g}.png").convert("RGB") for g in ("SOD1", "TARDBP", "FUS", "VCP")]
gap, left = 40, 110
W = max(i.width for i in ims) + left
H = sum(i.height for i in ims) + gap * 3
out = Image.new("RGB", (W, H), "white"); d = ImageDraw.Draw(out)
f = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 80)
y = 0
for lab, im in zip("abcd", ims):
    out.paste(im, (left, y)); d.text((5, y), lab, font=f, fill="black"); y += im.height + gap
for ext in ("tif", "png", "pdf"):
    kw = {"compression": "tiff_lzw"} if ext == "tif" else {}
    out.save(RES / f"Figure1.{ext}", dpi=(600, 600), **kw)
print(out.size, f"{out.width/600:.2f} x {out.height/600:.2f} in")
