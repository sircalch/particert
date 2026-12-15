"""Build-time assets of the standalone app: the icon (particert.ico/.png)
and the Windows version resource (version_info.txt), written next to this
script. Run before PyInstaller; nothing here is committed."""

import re
from pathlib import Path

from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent


def icon(size: int = 256) -> Image.Image:
    """A blue tile with three particles and a measuring line."""
    s = size
    im = Image.new("RGBA", (s, s), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    d.rounded_rectangle([0, 0, s - 1, s - 1], radius=s // 5, fill=(31, 95, 168, 255))
    for cx, cy, r in ((0.36, 0.40, 0.20), (0.70, 0.33, 0.12), (0.64, 0.70, 0.15)):
        d.ellipse([(cx - r) * s, (cy - r) * s, (cx + r) * s, (cy + r) * s], fill=(255, 255, 255, 255))
    w = max(2, s // 28)
    y = 0.40 * s
    d.line([(0.16 * s, y), (0.56 * s, y)], fill=(255, 196, 0, 255), width=w)
    for x in (0.16 * s, 0.56 * s):
        d.line([(x, y - 0.06 * s), (x, y + 0.06 * s)], fill=(255, 196, 0, 255), width=w)
    return im


def version_info(version: str) -> str:
    nums = [int(x) for x in re.findall(r"\d+", version)[:3]] + [0]
    t = tuple((nums + [0, 0, 0, 0])[:4])
    return f"""VSVersionInfo(
  ffi=FixedFileInfo(filevers={t}, prodvers={t}, mask=0x3f, flags=0x0, OS=0x40004,
                    fileType=0x1, subtype=0x0, date=(0, 0)),
  kids=[
    StringFileInfo([StringTable('040904B0', [
      StringStruct('CompanyName', 'Andrés Monreal Hernández'),
      StringStruct('FileDescription', 'PartiCert - particle size with certified uncertainty'),
      StringStruct('FileVersion', '{version}'),
      StringStruct('InternalName', 'PartiCert'),
      StringStruct('LegalCopyright', 'MIT License'),
      StringStruct('OriginalFilename', 'PartiCert.exe'),
      StringStruct('ProductName', 'PartiCert'),
      StringStruct('ProductVersion', '{version}')])]),
    VarFileInfo([VarStruct('Translation', [1033, 1200])])
  ]
)
"""


if __name__ == "__main__":
    pyproject = (HERE.parent / "pyproject.toml").read_text(encoding="utf-8")
    version = re.search(r'^version\s*=\s*"([^"]+)"', pyproject, re.M).group(1)
    big = icon(256)
    big.save(HERE / "particert.ico", sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
    big.save(HERE / "particert.png")
    (HERE / "version_info.txt").write_text(version_info(version), encoding="utf-8")
    print("assets for PartiCert", version)
