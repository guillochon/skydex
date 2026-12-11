"""The MPC's observations (ADES) and orbit of 2022 TW58. -> mpc_obs.json, mpc_obs80.txt, mpc_orb.json"""
import json
import requests

r = requests.get("https://data.minorplanetcenter.net/api/get-obs",
                 json={"desigs": ["2022 TW58"], "output_format": ["OBS80", "ADES_DF"]}, timeout=120)
r.raise_for_status()
d = r.json()
json.dump([{"ADES_DF": d[0]["ADES_DF"], "OBS80": d[0]["OBS80"]}], open("mpc_obs.json", "w"), indent=1)
open("mpc_obs80.txt", "w").write(d[0]["OBS80"])
o = requests.get("https://data.minorplanetcenter.net/api/get-orb", json={"desig": "2022 TW58"}, timeout=120)
o.raise_for_status()
json.dump(o.json(), open("mpc_orb.json", "w"), indent=1)
k = o.json()[0]["mpc_orb"]["KEP"] if isinstance(o.json()[0]["mpc_orb"], dict) else o.json()[0]["mpc_orb"][0]["KEP"]
print(len(d[0]["ADES_DF"]), "observations;", dict(zip(k["coefficient_names"], zip(k["coefficient_values"], k["coefficient_uncertainties"]))))
