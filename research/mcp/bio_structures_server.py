"""Local MCP server: protein structures and sequences (RCSB PDB, UniProt, AlphaFold DB).

Written for this project 2026-12-04 instead of installing a third-party MCP server, so that no
unvetted code runs on the PI's laptop. Python standard library only; read-only HTTP GET/POST to
three public APIs; no credentials, no personal data in any request (generic User-Agent).

Tools: pdb_search, pdb_entry, pdb_sequence, uniprot_search, uniprot_entry, alphafold_model.

Run by the MCP host over stdin/stdout (see .mcp.json). Self-test without a host:
    ../.venv/bin/python mcp/bio_structures_server.py --selftest
"""
import json
import sys
import urllib.error
import urllib.parse
import urllib.request

UA = "biophysics-research-mcp/1.0 (local research script)"
TIMEOUT = 30
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_DATA = "https://data.rcsb.org/rest/v1/core"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
AFDB = "https://alphafold.ebi.ac.uk/api/prediction"


def _get(url, data=None):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    if data is not None:
        req.data = json.dumps(data).encode()
        req.add_header("Content-Type", "application/json")
    try:
        with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
            body = r.read().decode("utf-8", "replace")
            if not body.strip():
                return None                      # RCSB returns 204 with no body for "no hits"
            return json.loads(body)
    except urllib.error.HTTPError as e:
        return {"_error": f"HTTP {e.code}", "_detail": e.read().decode("utf-8", "replace")[:300]}
    except Exception as e:                        # noqa: BLE001  (network/JSON problems are data here)
        return {"_error": type(e).__name__, "_detail": str(e)[:300]}


# ------------------------------------------------------------------ tools
def pdb_search(query, rows=10):
    """Full-text search of the PDB. Returns matching entry IDs with scores."""
    body = {"query": {"type": "terminal", "service": "full_text", "parameters": {"value": query}},
            "return_type": "entry",
            "request_options": {"paginate": {"start": 0, "rows": int(rows)}}}
    d = _get(RCSB_SEARCH, body)
    if d is None:
        return {"query": query, "total_count": 0, "ids": [],
                "note": "no hits (the PDB holds no entry whose text matches)"}
    if "_error" in d:
        return d
    return {"query": query, "total_count": d.get("total_count"),
            "ids": [x["identifier"] for x in d.get("result_set", [])]}


def pdb_entry(pdb_id):
    """Metadata for one PDB entry: title, method, resolution, ligands, citation."""
    d = _get(f"{RCSB_DATA}/entry/{urllib.parse.quote(pdb_id)}")
    if d is None:
        return {"_error": "not_found", "pdb_id": pdb_id}
    if "_error" in d:
        return d
    info = d.get("rcsb_entry_info", {})
    cit = (d.get("citation") or [{}])[0]
    return {"pdb_id": d.get("rcsb_id"), "title": (d.get("struct") or {}).get("title"),
            "methods": [m.get("method") for m in d.get("exptl", [])],
            "resolution_A": info.get("resolution_combined"),
            "deposited": (d.get("rcsb_accession_info") or {}).get("deposit_date"),
            "polymer_entities": info.get("polymer_entity_count"),
            "nonpolymer_entities": info.get("nonpolymer_entity_count"),
            "ligand_ids": info.get("nonpolymer_bound_components") or [],
            "citation": {"title": cit.get("title"), "journal": cit.get("rcsb_journal_abbrev"),
                         "year": cit.get("year"), "doi": cit.get("pdbx_database_id_doi")}}


def pdb_sequence(pdb_id, max_entities=10):
    """One-letter sequences of the polymer chains of a PDB entry, with their source organisms."""
    e = _get(f"{RCSB_DATA}/entry/{urllib.parse.quote(pdb_id)}")
    if e is None:
        return {"_error": "not_found", "pdb_id": pdb_id}
    if "_error" in e:
        return e
    ids = (e.get("rcsb_entry_container_identifiers") or {}).get("polymer_entity_ids") or []
    out = []
    for eid in ids[: int(max_entities)]:
        p = _get(f"{RCSB_DATA}/polymer_entity/{urllib.parse.quote(pdb_id)}/{eid}")
        if not p or "_error" in p:
            continue
        poly = p.get("entity_poly") or {}
        out.append({"entity_id": eid,
                    "description": ((p.get("rcsb_polymer_entity") or {}).get("pdbx_description")),
                    "type": poly.get("rcsb_entity_polymer_type"),
                    "length": poly.get("rcsb_sample_sequence_length"),
                    "organisms": [o.get("ncbi_scientific_name")
                                  for o in p.get("rcsb_entity_source_organism", [])],
                    "sequence": poly.get("pdbx_seq_one_letter_code_can")})
    return {"pdb_id": pdb_id, "entities": out, "n_polymer_entities": len(ids)}


def uniprot_search(query, size=5, reviewed_only=False):
    """Search UniProtKB. Returns accession, name, organism, length for each hit."""
    q = f"({query}) AND (reviewed:true)" if reviewed_only else query
    url = (f"{UNIPROT}/search?" + urllib.parse.urlencode(
        {"query": q, "size": int(size),
         "fields": "accession,id,protein_name,organism_name,organism_id,length,reviewed"}))
    d = _get(url)
    if not d or "_error" in d:
        return d or {"_error": "empty_response"}
    out = []
    for r in d.get("results", []):
        pn = ((r.get("proteinDescription") or {}).get("recommendedName") or {}).get("fullName", {})
        out.append({"accession": r.get("primaryAccession"), "id": r.get("uniProtkbId"),
                    "name": pn.get("value"), "organism": (r.get("organism") or {}).get("scientificName"),
                    "taxon_id": (r.get("organism") or {}).get("taxonId"),
                    "length": (r.get("sequence") or {}).get("length"),
                    "reviewed": r.get("entryType", "").startswith("UniProtKB reviewed")})
    return {"query": q, "n": len(out), "hits": out}


def uniprot_entry(accession, with_sequence=True, max_features=40):
    """One UniProt entry: organism, length, sequence, and its annotated features."""
    d = _get(f"{UNIPROT}/{urllib.parse.quote(accession)}")
    if not d or "_error" in d:
        return d or {"_error": "empty_response"}
    pn = ((d.get("proteinDescription") or {}).get("recommendedName") or {}).get("fullName", {})
    feats = []
    for f in (d.get("features") or [])[: int(max_features)]:
        loc = f.get("location") or {}
        feats.append({"type": f.get("type"), "description": f.get("description"),
                      "start": ((loc.get("start") or {}).get("value")),
                      "end": ((loc.get("end") or {}).get("value"))})
    seq = (d.get("sequence") or {})
    res = {"accession": d.get("primaryAccession"), "id": d.get("uniProtkbId"), "name": pn.get("value"),
           "organism": (d.get("organism") or {}).get("scientificName"),
           "taxon_id": (d.get("organism") or {}).get("taxonId"),
           "length": seq.get("length"), "features": feats,
           "genes": [((g.get("geneName") or {}).get("value")) for g in (d.get("genes") or [])]}
    if with_sequence:
        res["sequence"] = seq.get("value")
    return res


def alphafold_model(accession):
    """AlphaFold DB prediction for a UniProt accession: mean pLDDT and model file URLs."""
    d = _get(f"{AFDB}/{urllib.parse.quote(accession)}")
    if d is None:
        return {"_error": "not_found", "accession": accession, "note": "no AlphaFold model"}
    if isinstance(d, dict) and "_error" in d:
        return d
    out = []
    for m in (d if isinstance(d, list) else [d]):
        out.append({"model_id": m.get("modelEntityId"), "version": m.get("latestVersion"),
                    "mean_plddt": m.get("globalMetricValue"), "created": m.get("modelCreatedDate"),
                    "uniprot_length": m.get("uniprotEnd"), "organism": m.get("organismScientificName"),
                    "pdb_url": m.get("pdbUrl"), "cif_url": m.get("cifUrl"),
                    "pae_url": m.get("paeDocUrl") or m.get("paeImageUrl")})
    return {"accession": accession, "models": out}


TOOLS = [
    {"name": "pdb_search", "fn": pdb_search,
     "description": "Full-text search of the RCSB Protein Data Bank; returns matching PDB entry IDs. "
                    "An empty result means no entry's text matches (useful negative evidence).",
     "inputSchema": {"type": "object", "required": ["query"], "properties": {
         "query": {"type": "string", "description": "Free text, e.g. a ligand or protein name"},
         "rows": {"type": "integer", "description": "Max IDs to return (default 10)"}}}},
    {"name": "pdb_entry", "fn": pdb_entry,
     "description": "Metadata for one PDB entry: title, experimental method, resolution, bound ligand "
                    "IDs, entity counts and the primary citation.",
     "inputSchema": {"type": "object", "required": ["pdb_id"], "properties": {
         "pdb_id": {"type": "string", "description": "4-character PDB ID, e.g. 5LZS"}}}},
    {"name": "pdb_sequence", "fn": pdb_sequence,
     "description": "One-letter sequences of a PDB entry's polymer chains, with source organisms.",
     "inputSchema": {"type": "object", "required": ["pdb_id"], "properties": {
         "pdb_id": {"type": "string"},
         "max_entities": {"type": "integer", "description": "Max chains to fetch (default 10)"}}}},
    {"name": "uniprot_search", "fn": uniprot_search,
     "description": "Search UniProtKB; returns accession, protein name, organism, taxon id and length.",
     "inputSchema": {"type": "object", "required": ["query"], "properties": {
         "query": {"type": "string", "description": "UniProt query syntax or free text"},
         "size": {"type": "integer", "description": "Max hits (default 5)"},
         "reviewed_only": {"type": "boolean", "description": "Swiss-Prot entries only"}}}},
    {"name": "uniprot_entry", "fn": uniprot_entry,
     "description": "One UniProt entry: organism, gene names, length, amino-acid sequence and features "
                    "(domains, binding sites, modified residues).",
     "inputSchema": {"type": "object", "required": ["accession"], "properties": {
         "accession": {"type": "string", "description": "UniProt accession, e.g. P68104"},
         "with_sequence": {"type": "boolean", "description": "Include the sequence (default true)"},
         "max_features": {"type": "integer", "description": "Max features (default 40)"}}}},
    {"name": "alphafold_model", "fn": alphafold_model,
     "description": "AlphaFold DB prediction for a UniProt accession: mean pLDDT confidence and the "
                    "URLs of the model files. Does not download them.",
     "inputSchema": {"type": "object", "required": ["accession"], "properties": {
         "accession": {"type": "string", "description": "UniProt accession, e.g. P68104"}}}},
]
BY_NAME = {t["name"]: t["fn"] for t in TOOLS}


# ------------------------------------------------------------------ MCP plumbing
def _send(msg):
    sys.stdout.write(json.dumps(msg) + "\n")
    sys.stdout.flush()


def handle(msg):
    """Returns a response dict, or None for a notification."""
    mid, method, params = msg.get("id"), msg.get("method"), msg.get("params") or {}
    if method == "initialize":
        return {"jsonrpc": "2.0", "id": mid, "result": {
            "protocolVersion": "2024-11-05", "capabilities": {"tools": {}},
            "serverInfo": {"name": "bio-structures", "version": "1.0.0"}}}
    if method in ("notifications/initialized", "notifications/cancelled"):
        return None
    if method == "ping":
        return {"jsonrpc": "2.0", "id": mid, "result": {}}
    if method == "tools/list":
        return {"jsonrpc": "2.0", "id": mid, "result": {"tools": [
            {k: t[k] for k in ("name", "description", "inputSchema")} for t in TOOLS]}}
    if method == "tools/call":
        name = params.get("name")
        if name not in BY_NAME:
            return {"jsonrpc": "2.0", "id": mid,
                    "error": {"code": -32602, "message": f"unknown tool: {name}"}}
        try:
            out = BY_NAME[name](**(params.get("arguments") or {}))
        except TypeError as e:
            return {"jsonrpc": "2.0", "id": mid,
                    "error": {"code": -32602, "message": f"bad arguments: {e}"}}
        except Exception as e:                    # noqa: BLE001  (never kill the server on one call)
            out = {"_error": type(e).__name__, "_detail": str(e)[:300]}
        is_err = isinstance(out, dict) and "_error" in out
        return {"jsonrpc": "2.0", "id": mid, "result": {
            "content": [{"type": "text", "text": json.dumps(out, indent=1)}], "isError": is_err}}
    if mid is None:
        return None                               # unknown notification: ignore
    return {"jsonrpc": "2.0", "id": mid, "error": {"code": -32601, "message": f"no method {method}"}}


def main():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except json.JSONDecodeError:
            _send({"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": "parse error"}})
            continue
        resp = handle(msg)
        if resp is not None:
            _send(resp)


def selftest():
    checks = [
        ("tools/list", lambda: len(handle({"jsonrpc": "2.0", "id": 1, "method": "tools/list"})
                                   ["result"]["tools"]) == len(TOOLS)),
        ("initialize", lambda: handle({"jsonrpc": "2.0", "id": 1, "method": "initialize"})
         ["result"]["serverInfo"]["name"] == "bio-structures"),
        ("notification ignored", lambda: handle({"jsonrpc": "2.0", "method": "notifications/initialized"})
         is None),
        ("unknown tool errors", lambda: "error" in handle(
            {"jsonrpc": "2.0", "id": 1, "method": "tools/call", "params": {"name": "nope"}})),
        ("pdb_search hit", lambda: "5LZS" in pdb_search("didemnin")["ids"]),
        ("pdb_search no hit", lambda: pdb_search("ternatin")["total_count"] == 0),
        ("pdb_entry", lambda: pdb_entry("5LZS")["resolution_A"] == [3.31]),
        ("pdb_entry bad id", lambda: "_error" in pdb_entry("ZZZZ")),
        ("pdb_sequence", lambda: pdb_sequence("5LZS", max_entities=1)["entities"][0]["sequence"]
         .startswith("MGRVIRGQRK")),
        ("uniprot_search", lambda: any(h["accession"] == "P68104" for h in
                                       uniprot_search("EEF1A1 human", size=10, reviewed_only=True)["hits"])),
        ("uniprot_entry", lambda: uniprot_entry("P68104")["length"] == 462),
        ("uniprot A399", lambda: uniprot_entry("P68104")["sequence"][398] == "A"),
        ("alphafold", lambda: alphafold_model("P68104")["models"][0]["mean_plddt"] > 50),
        ("alphafold missing", lambda: "_error" in alphafold_model("XXXXXX")),
    ]
    bad = 0
    for name, fn in checks:
        try:
            ok = bool(fn())
        except Exception as e:                    # noqa: BLE001
            ok, name = False, f"{name} [{type(e).__name__}: {e}]"
        bad += not ok
        print(("PASS  " if ok else "FAIL  ") + name)
    print(f"{len(checks) - bad}/{len(checks)} passed")
    return bad


if __name__ == "__main__":
    sys.exit(selftest() and 1 if "--selftest" in sys.argv else main())
