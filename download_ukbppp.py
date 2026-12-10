#!/usr/bin/env python3
import os, re, sys

try:
    import synapseclient, synapseutils
except ImportError:
    sys.exit("synapseclient is not installed. Run:  python3 -m pip install --user synapseclient")

PROJECT  = "syn51364943"
GENES    = ["ACE", "GDF15", "PCSK9"]
CHROMS   = ["1", "17", "19"]
OUT      = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ukbppp")
os.makedirs(OUT, exist_ok=True)

token = os.environ.get("SYNAPSE_AUTH_TOKEN", "").strip()
if not token:
    sys.exit('No token found. In the Terminal first type:  export SYNAPSE_AUTH_TOKEN="your-token"')

syn = synapseclient.Synapse(silent=True)
try:
    syn.login(authToken=token)
except Exception as e:
    sys.exit("Login failed (token wrong or expired?): %s" % e)
print("Logged in to Synapse.")

tar_pat = {g: re.compile(r"^%s_.*\.tar$" % g) for g in GENES}
map_pat = {c: re.compile(r"^olink_rsid_map_mac5_info03_b0_7_chr%s_patched_v2\.tsv\.gz$" % c) for c in CHROMS}
found_tar = {g: [] for g in GENES}
found_map = {}

print("Searching the UKB-PPP project (takes 1-3 minutes) ...")
for (dname, did), _subdirs, files in synapseutils.walk(syn, PROJECT, includeTypes=["folder", "file"]):
    for fname, fid in files:
        for g, p in tar_pat.items():
            if p.match(fname):
                found_tar[g].append((dname, fname, fid))
        for c, p in map_pat.items():
            if p.match(fname) and c not in found_map:
                found_map[c] = (dname, fname, fid)

def pick_european(hits):
    # prefer a folder whose path says European + discovery, then European, then anything
    def score(h):
        d = h[0].lower()
        return (("europ" in d) * 2 + ("discovery" in d) * 1, -len(d))
    return sorted(hits, key=score, reverse=True)[0] if hits else None

todo = []
for g in GENES:
    h = pick_european(found_tar[g])
    if h: todo.append(h); print("  found %-6s -> %s/%s" % (g, h[0], h[1]))
    else: print("  NOT FOUND: tar file for %s" % g)
for c in CHROMS:
    h = found_map.get(c)
    if h: todo.append(h); print("  found chr%-3s rsID map -> %s/%s" % (c, h[0], h[1]))
    else: print("  NOT FOUND: rsID map for chromosome %s" % c)

for dname, fname, fid in todo:
    dest = os.path.join(OUT, fname)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        print("  already downloaded: %s" % fname); continue
    print("  downloading %s ..." % fname)
    try:
        syn.get(fid, downloadLocation=OUT, ifcollision="overwrite.local")
    except Exception as e:
        msg = str(e)
        if "403" in msg or "ccess" in msg or "terms" in msg.lower():
            print("  ACCESS DENIED for %s. Open https://www.synapse.org/Synapse:%s in the browser, "
                  "accept the data-use terms, then run this script again." % (fname, PROJECT))
        else:
            print("  PROBLEM with %s: %s" % (fname, msg))

print("\nFiles now in %s:" % OUT)
for f in sorted(os.listdir(OUT)):
    print("  %-75s %8.1f MB" % (f, os.path.getsize(os.path.join(OUT, f)) / 1e6))
print("==== UKB-PPP DOWNLOAD DONE ====  Next: open R6_protein_pQTL_MR.R in RStudio and click Source.")
