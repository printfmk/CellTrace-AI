"""Validate structured suggestions offline. No model invocation or credential handling."""
from extractor import accessions, RRID, extract
from ct_vocab import family, DASH

ROLES={"use","control","negated","citation","background","unknown","data_availability"}
FIELDS=("doc_id","location","quote","role","cell_raw","cell_norm","source","rrid","experiment")
LITERAL=("cell_raw","source","catalog","species_raw","tissue","authentication","auth_result","comparison")

def validate_model_claims(blocks: dict[str,str], annotations: list[dict], *, model: str) -> list[dict]:
    """One document per call. Reject unsupported literal claims; never infer sample identity."""
    if not isinstance(model,str) or not model.strip():
        raise ValueError("model identifier required")
    if not isinstance(annotations,list) or any(not isinstance(c,dict) for c in annotations):
        raise ValueError("expected a JSON array of objects")
    out=[]
    doc_id=None
    for i,c in enumerate(annotations):
        def check(test,description):
            if not test:
                raise ValueError(f"claim {i}: {description}")
        check(all(isinstance(c.get(k),str) for k in FIELDS),"incomplete claim")
        doc_id = doc_id or c['doc_id']
        check(doc_id and c['doc_id']==doc_id,"use one document per validation call")
        check(c["role"] in ROLES,"invalid role")
        q = c['quote']
        check(q.strip() and c['location'] in blocks and q in blocks[c['location']],"missing literal quote at location")
        for k in LITERAL:
            check(isinstance(c.get(k,""),str) and c.get(k,"") in q,"missing literal " + k)
        tokens=c.get("accessions")
        check(isinstance(tokens,list) and all(isinstance(t,str) and t in accessions(q) for t in tokens),"unanchored accession")
        check(c["cell_raw"] or (c["role"]=="data_availability" and tokens),"missing entity")
        if c["cell_raw"]:
            suggestions=extract(c["cell_raw"],doc_id)
            check(any(x["cell_norm"]==c["cell_norm"].translate(DASH) for x in suggestions)
                  or (not suggestions and c["cell_norm"]==c["cell_raw"]),"nonliteral normalization")
        else:
            check(not c["cell_norm"],"orphan normalized name")
        rid=c["rrid"].replace(" ","").upper().removeprefix("RRID:")
        check(not rid or rid in {"CVCL_"+m[1].upper() for m in RRID.finditer(q)},"unanchored RRID")
        variables=c.get("variables",[])
        check(isinstance(variables,list) and all(isinstance(v,str) and v and v in q for v in variables),"unanchored variable")
        # Whitelist extracted fields. Discard any model-written sample IDs, URLs,
        # verdicts, executable instructions or other extra keys.
        row={k:c.get(k,"") for k in set(FIELDS+LITERAL)}
        row.update(method="AI · "+model,accessions=tokens,variables=variables,parent=family(c["cell_raw"]),
                   rrid=("RRID:"+rid if rid else ""),scope_note="文字锚点已核，语义归属仍待人工核实。")
        row["field_status"]={k:("REPORTED" if row[k] else "NOT_REPORTED") for k in LITERAL}
        out.append(dict(sorted(row.items())))
    return out
