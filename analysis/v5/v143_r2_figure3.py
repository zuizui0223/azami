"""Render the adopted R2 Figure 3 from the same frozen, verified table.
No private data, model fitting, inference, or alternative designs.
"""
import argparse
import hashlib
from pathlib import Path
from xml.etree import ElementTree as ET
from analysis.v5 import v143_r2_report_frozen as report

OUT = Path(__file__).resolve().parents[2] / "manuscripts/v5_two_part_20261126/figures/Figure_3_adopted_R2.svg"
AXES = [["annual_rain","Annual precipitation"],["mean_temperature","Mean annual temperature"],["radiation","Shortwave radiation"],["temperature_seasonality","Temperature seasonality"],["precipitation_seasonality","Precipitation seasonality"]]
TRAITS = [["angle","A  Head angle"],["chroma","B  Chroma"],["outline","C  Outline aspect ratio"]]
PRE = "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"180mm\" height=\"71.25mm\" viewBox=\"0 0 960 380\" role=\"img\" aria-labelledby=\"title desc\">\n<title id=\"title\">Regional climate associations of three capitulum traits</title>\n<desc id=\"desc\">Three panels show all five partial climate coefficients for image-referenced head angle, chroma, and outline aspect ratio at 1 and 5 degrees. Points and lines are estimates and conditional pointwise 95% Matérn intervals. None of the historical 30 tests survived Holm correction.</desc>\n<rect width=\"960\" height=\"380\" fill=\"white\"/>\n<g font-family=\"Arial, Helvetica, sans-serif\" fill=\"#202124\" font-size=\"14\">\n<circle cx=\"240\" cy=\"23\" r=\"4.6\" fill=\"#2166AC\" stroke=\"#2166AC\"/>\n<text x=\"252\" y=\"28\">1° primary (63 eligible taxa)</text>\n<rect x=\"543.5\" y=\"18.5\" width=\"9\" height=\"9\" fill=\"white\" stroke=\"#B35806\" stroke-width=\"2\"/>\n<text x=\"561\" y=\"28\">5° coarse support (31 eligible taxa)</text>\n"
POST = "<text x=\"558\" y=\"335\" text-anchor=\"middle\" font-size=\"15\">Standardized partial coefficient (β)</text>\n<text x=\"18\" y=\"362\" font-size=\"12.5\">Conditional pointwise 95% intervals; historical Holm correction: 0/30 supported. Shared observations, different taxon sets.</text>\n</g>\n</svg>\n"

def xpos(panel, value):
    return 184 + panel * 262 + ((value + .45) / .9) * 225

def n(value):
    return f"{value:.3f}"

def render(model):
    parts = [PRE.rstrip()]
    for i, (_, label) in enumerate(AXES):
        parts.append(f'<text x="18" y="{101+i*40}">{label}</text>')
    for p, (trait, title) in enumerate(TRAITS):
        left = 184 + p*262
        parts.append(f'<text x="{left}" y="64" font-weight="bold" font-size="17">{title}</text>')
        for tick in (-.4, -.2, 0., .2, .4):
            xx = n(xpos(p, tick))
            color = "#777777" if tick == 0 else "#e5e5e5"
            width = "1.3" if tick == 0 else "1"
            dash = ' stroke-dasharray="4 3"' if tick == 0 else ""
            parts.append(f'<line x1="{xx}" y1="78" x2="{xx}" y2="280" stroke="{color}" stroke-width="{width}"{dash}/>')
            label = "0" if tick == 0 else f"{tick:.1f}".replace("-", "−")
            parts.append(f'<text x="{xx}" y="303" text-anchor="middle" font-size="12.5">{label}</text>')
        parts.append(f'<line x1="{n(left)}" y1="281" x2="{n(left+225)}" y2="281" stroke="#777777" stroke-width="1"/>')
        for i, (axis, _) in enumerate(AXES):
            for d in (1, 5):
                r = model[d, trait, axis]
                bv, lv, hv = (float(r[k]) for k in ("beta", "conditional_model_lo", "conditional_model_hi"))
                if not -.45 <= lv <= bv <= hv <= .45:
                    raise ValueError("Figure interval outside fixed axes")
                color = "#2166AC" if d == 1 else "#B35806"
                y = 96 + i*40 + (-6 if d == 1 else 6)
                b, lo, hi = (xpos(p, v) for v in (bv, lv, hv))
                parts.append(f'<g data-trait="{trait}" data-axis="{axis}" data-grain="{d}" data-beta="{r["beta"]}" data-lo="{r["conditional_model_lo"]}" data-hi="{r["conditional_model_hi"]}" stroke="{color}" stroke-width="1.8" stroke-linecap="round">')
                parts.append(f'<line x1="{n(lo)}" y1="{y}" x2="{n(hi)}" y2="{y}"/>')
                parts.append(f'<path d="M {n(lo)} {y-3} V {y+3} M {n(hi)} {y-3} V {y+3}" fill="none"/>')
                if d == 1:
                    parts.append(f'<circle cx="{n(b)}" cy="{y}" r="4.3" fill="{color}"/>')
                else:
                    parts.append(f'<rect x="{n(b-4)}" y="{y-4}" width="8" height="8" fill="white"/>')
                parts.append("</g>")
    parts.append(POST.rstrip())
    return "\n".join(parts)+"\n"

def verify(svg, model):
    root = ET.fromstring(svg)
    plotted = {}
    for elem in root.iter("{http://www.w3.org/2000/svg}g"):
        a = elem.attrib
        if "data-trait" not in a:
            continue
        key = (int(a["data-grain"]), a["data-trait"], a["data-axis"])
        if key in plotted:
            raise ValueError("Duplicate plotted key")
        plotted[key] = (a["data-beta"], a["data-lo"], a["data-hi"])
    expected = {k: tuple(r[c] for c in ("beta","conditional_model_lo","conditional_model_hi")) for k,r in model.items()}
    if len(plotted) != 30 or plotted != expected:
        raise ValueError("Figure coefficient/interval inventory drift")
    return len(plotted)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    args = p.parse_args()
    model, _ = report.main()
    svg = render(model)
    count = verify(svg, model)
    if args.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(svg, encoding="utf-8", newline="\n")
    elif args.check:
        if OUT.read_text(encoding="utf-8") != svg:
            raise ValueError("Committed Figure 3 differs from frozen render")
    else:
        print(svg, end="")
        return
    print(f"R2_FIGURE3_VERIFIED: {count} plotted estimates and intervals; SHA256 {hashlib.sha256(svg.encode()).hexdigest()}; no model fit")

if __name__ == "__main__":
    main()
