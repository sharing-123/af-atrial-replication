"""Draws the number cards for the README from docs/evidence.json."""
import json
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
e = json.loads((ROOT / "docs/evidence.json").read_text())
cards = [("4", "patients in two datasets", 0), ("0", "scan days shared in two datasets", 1), (f"{e['claims']['rate']:.1%}", f"of {e['claims']['n']} claims replicated", 0), (f"{e['genes']['core']}", f"core genes from {e['genes']['n']:,}", 1), ("0.94", "pooled g, interval includes 0", 0)]
for mode, bg, line, main, alt, soft in (("dark", "#0b101b", "#2b364a", "#e6c48e", "#ff5a6c", "#9aa6b8"), ("light", "#fbf8f3", "#ddd2c0", "#8a5f1f", "#b3122e", "#5b6472")):
    s = f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 168" width="1200" height="168" role="img" aria-label="{"; ".join(a + " " + b for a, b, _ in cards)}"><style>@keyframes r{{from{{opacity:0;transform:translateY(10px)}}}}g{{animation:r .9s ease-out both}}@media (prefers-reduced-motion:reduce){{g{{animation:none}}}}</style>'
    for i, (a, b, k) in enumerate(cards):
        x = 1 + i * 240.5
        s += f'<g style="animation-delay:{i * 0.14:.2f}s"><rect x="{x}" y="1" width="230" height="166" rx="4" fill="{bg}" stroke="{line}"/><path d="M{x + 14} 15h22M{x + 14} 15v22M{x + 216} 153h-22M{x + 216} 153v-22" stroke="{main}" fill="none"/><text x="{x + 115}" y="88" font-family="Playfair Display,Didot,Palatino,Georgia,serif" font-size="50" fill="{main if k else alt}" text-anchor="middle">{a}</text><text x="{x + 115}" y="124" font-family="Hanken Grotesk,Segoe UI,Helvetica,Arial,sans-serif" font-size="14.5" fill="{soft}" text-anchor="middle">{b}</text></g>'
    (ROOT / f"assets/stats-{mode}.svg").write_text(s + "</svg>", encoding="utf-8")
