import urllib.request, pathlib, hashlib, csv, json
d=pathlib.Path("/data/sd-calibration-20261211/structural");d.mkdir(parents=True,exist_ok=True)
base="https://www2.census.gov/programs-surveys/popest/datasets/2020-2025/"
sources={"CA":base+"state/totals/NST-EST2025-ALLDATA.csv","SanDiego":base+"counties/totals/co-est2025-alldata.csv"}
cols=["POPESTIMATE","BIRTHS","DEATHS","INTERNATIONALMIG","DOMESTICMIG","NETMIG","RESIDUAL"]
case_counts={"CA":[1706,1749,1848,2114,2109,2150],"SanDiego":[193,201,208,241,247,265]}
allrows=[]
for loc,url in sources.items():
    req=urllib.request.Request(url,headers={"User-Agent":"MITUS academic research"})
    with urllib.request.urlopen(req,timeout=90) as response: raw=response.read()
    sha=hashlib.sha256(raw).hexdigest();(d/(loc+"_census_raw.csv")).write_bytes(raw)
    rows=list(csv.DictReader(raw.decode("latin-1").splitlines()))
    selected=[r for r in rows if r.get("NAME")=="California"] if loc=="CA" else [r for r in rows if r.get("STATE","").lstrip("0")=="6" and r.get("COUNTY","").lstrip("0")=="73"]
    if len(selected)!=1: raise RuntimeError("Ambiguous census row "+loc+" "+str(len(selected)))
    row=selected[0]
    print("CENSUS_SOURCE",loc,url,sha,flush=True)
    for y,cases in zip(range(2020,2026),case_counts[loc]):
        v={"loc":loc,"year":y,"cases":cases,**{k.lower():int(row[k+str(y)]) for k in cols}}
        print("CENSUS_OBS",json.dumps(v),flush=True);allrows.append(v)
with (d/"observations.csv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(allrows[0]));w.writeheader();w.writerows(allrows)
