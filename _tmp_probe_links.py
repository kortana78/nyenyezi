import json, numpy as np
from astra.selection.field_selection import greedy_select, score_candidate_field
from astra.core.provenance import ObservationRecord

cache = json.load(open('results/NYENYEZI-002/field_selection_grid_cache.json'))
cat = json.load(open('results/NYENYEZI-002/search_field_catalogue.json'))['fields']

def high_cadence_nights(recs, min_gap=3, max_gap=90):
    nights = {}
    for r in recs:
        nights.setdefault(int(np.floor(r.mid_exposure_mjd-0.5)), []).append(r)
    good = []
    for n, rs in nights.items():
        rs.sort(key=lambda x:x.mid_exposure_mjd)
        n_usable = 0
        for a_i,a in enumerate(rs):
            for b in rs[a_i+1:]:
                g=(b.mid_exposure_mjd-a.mid_exposure_mjd)*1440
                if min_gap<=g<=max_gap and a.filtercode==b.filtercode: n_usable+=1
        if n_usable: good.append((n,len(rs),n_usable))
    return good

for f in cat:
    e = next((x for x in cache if abs(x['lon']-f['ecliptic_lon_deg'])<1e-6 and abs(x['lat']-f['ecliptic_lat_deg'])<1e-6), None)
    fs,cc,q = f['dominant_subfield'].split('/'); key=(int(fs),int(cc[1:]),int(q[1:]))
    recs=[ObservationRecord(**{k:v for k,v in r.items() if k in ObservationRecord.__dataclass_fields__}) for r in e['records']]
    sub=[r for r in recs if (r.field,r.ccdid,r.qid)==key]
    good=high_cadence_nights(sub)
    print(f"field {f['rank']:02d} sub={f['dominant_subfield']} exp={len(sub)} good_nights={len(good)} triples={sum(1 for x in good if x[2]>=2)}")
