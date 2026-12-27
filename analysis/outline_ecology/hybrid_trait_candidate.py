"""Development candidate based on the 22-photo diagnostic.
Do not replace frozen orientation estimates without held-out validation.
Keep the original angle whenever valid; only offer a flagged anatomical
fallback for an unmeasurable original angle. Chroma has its own candidate.
"""
import math
def choose(legacy, anatomical):
    ang=legacy['angle']; chroma=float('nan'); route='legacy' if math.isfinite(ang) else 'unavailable'
    if anatomical is not None:
        chroma=anatomical['chroma']
        # Post-development thresholds: require sharp separation for fallback.
        # These do NOT independently validate front-view or ambiguous axis.
        if (not math.isfinite(ang) and anatomical['confident']
            and anatomical['split_score']>=25 and abs(anatomical['sign_cue'])>=20
            and anatomical['anisotropy']>=1.12):
            ang=anatomical['angle'];route='anatomical_fallback_candidate'
    return dict(angle=ang,chroma=chroma,angle_route=route)
