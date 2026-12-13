"""Bounded schema-only inspection of the exact previously authenticated archive."""
import argparse,collections,hashlib,json,shutil,sqlite3,tempfile
from pathlib import Path
from zipfile import ZipFile
from analysis.v5.part2_head_archive_format_probe import SHA,SIZE,signature
from analysis.v5.part2_recover_exhaustive_head_archive import KEYS,TRAITS,STATUS,BASENAMES

JSON_MEMBER=8*1024**2
JSON_TOTAL=256*1024**2
NODE_MEMBER=500000
NODE_TOTAL=2000000
SQLITE_TOTAL=1000000000
TABLE_CAP=2048
REQUIRED=set(KEYS+TRAITS+STATUS)

def coverage(keys):
    k=set(keys)
    return (len(k.intersection(KEYS)),len(k.intersection(TRAITS)),len(k.intersection(STATUS)))

def key_count(hist,keys):
    h=coverage(keys)
    hist[h]+=1

def sqlite_schema(path):
    hist=collections.Counter()
    stats=collections.Counter()
    con=sqlite3.connect(path.resolve().as_uri()+"?mode=ro&immutable=1",uri=True)
    try:
        con.enable_load_extension(False)
        con.execute("PRAGMA query_only=ON")
        con.execute("PRAGMA trusted_schema=OFF")
        # table_list explicitly distinguishes shadow/virtual tables from ordinary ones.
        tables=con.execute("PRAGMA main.table_list").fetchmany(TABLE_CAP+1)
        if len(tables)>TABLE_CAP:
            stats["table_cap_exceeded"]+=1
            return hist,stats
        for schema,name,kind,*_ in tables:
            if schema!="main":continue
            if kind!="table" or name.startswith("sqlite_"):
                stats["excluded_"+kind]+=1
                continue
            # Only inspect metadata, never select actual table values.
            rows=con.execute("SELECT name FROM pragma_table_xinfo(?,?)",(name,"main")).fetchall()
            key_count(hist,[r[0] for r in rows]);stats["ordinary_tables_inspected"]+=1
    finally:
        con.close()
    return hist,stats

def json_schema(doc,limit):
    hist=collections.Counter()
    stack=[iter((doc,))]
    nodes=0
    while stack:
        try:x=next(stack[-1])
        except StopIteration:
            stack.pop();continue
        if nodes>=limit:
            return hist,nodes,False
        nodes+=1
        if isinstance(x,dict):
            key_count(hist,x.keys())
            stack.append(iter(x.values()))
        elif isinstance(x,list):
            stack.append(iter(x))
    return hist,nodes,True

def hist_rows(h):
    return [dict(keys=k[0],traits=k[1],usability=k[2],objects=n,exact_candidate=(k==(3,3,3)))
            for k,n in sorted(h.items())]

def inspect(path,tmp,expected_sha=SHA,expected_size=SIZE,json_member=JSON_MEMBER,json_total=JSON_TOTAL,
            node_member=NODE_MEMBER,node_total=NODE_TOTAL,sqlite_total=SQLITE_TOTAL):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    assert path.stat().st_size==expected_size and h.hexdigest()==expected_sha,"source identity mismatch"
    by_format=collections.Counter();states=collections.Counter();sqlstates=collections.Counter()
    sqlhist=collections.Counter();jhist=collections.Counter()
    jbytes=0;nodes=0;sbytes=0;members=0
    manifest_matches=collections.Counter()
    with ZipFile(path) as z:
        for m in z.infolist():
            if m.is_dir():continue
            members+=1
            try:
                with z.open(m) as f:sig=signature(f.read(64))
            except (OSError,ValueError,RuntimeError):
                states["signature_unavailable"]+=1;continue
            by_format[sig]+=1
            if sig=="SQLITE":
                if sbytes+m.file_size>sqlite_total:
                    states["sqlite_byte_budget_skipped"]+=1;continue
                sbytes+=m.file_size
                try:
                    with tempfile.TemporaryDirectory(dir=tmp) as d:
                        p=Path(d)/"source.sqlite"
                        with z.open(m) as f,p.open("wb") as w:shutil.copyfileobj(f,w,1024*1024)
                        assert p.stat().st_size==m.file_size
                        hist,stats=sqlite_schema(p)
                    sqlhist.update(hist);sqlstates.update(stats)
                    states["sqlite_schema_partial" if stats["table_cap_exceeded"] else "sqlite_schema_complete"]+=1
                except (sqlite3.Error,OSError,RuntimeError,AssertionError,ValueError):
                    states["sqlite_schema_failed"]+=1
            elif sig=="JSON_LIKE":
                if m.file_size>json_member:
                    states["json_member_byte_budget_skipped"]+=1;continue
                if jbytes+m.file_size>json_total or nodes>=node_total:
                    states["json_global_budget_skipped"]+=1;continue
                jbytes+=m.file_size
                try:
                    with z.open(m) as f:b=f.read(json_member+1)
                    assert len(b)==m.file_size
                    doc=json.loads(b.decode("utf-8-sig"))
                except (ValueError,UnicodeError,RecursionError,OSError,RuntimeError,AssertionError):
                    states["json_parse_failed"]+=1;continue
                hist,n,complete=json_schema(doc,min(node_member,node_total-nodes))
                nodes+=n;jhist.update(hist)
                states["json_schema_complete" if complete else "json_node_budget_partial"]+=1
                # Count only exact known legacy basenames in bounded manifest structure.
                if Path(m.filename).suffix.lower()==".json" and complete:
                    stack=[iter((doc,))]
                    while stack:
                        try:x=next(stack[-1])
                        except StopIteration:stack.pop();continue
                        if isinstance(x,dict):
                            for k in x.keys():
                                for name in BASENAMES:
                                    if k==name or k.endswith("/"+name):manifest_matches[name]+=1
                            stack.append(iter(x.values()))
                        elif isinstance(x,list):stack.append(iter(x))
                        elif isinstance(x,str):
                            for name in BASENAMES:
                                if x==name or x.endswith("/"+name):manifest_matches[name]+=1
            else:
                states["other_signature_not_reopened"]+=1
    assert sum(states.values())==members
    return dict(status="HEAD_SCHEMA_INVENTORY_ONLY",source_sha256=expected_sha,source_bytes=expected_size,
        members=members,signatures=dict(by_format),member_status=dict(states),sqlite_schema_status=dict(sqlstates),
        sqlite_coverage=hist_rows(sqlhist),json_coverage=hist_rows(jhist),
        sqlite_exact_candidate_tables=sqlhist[(3,3,3)],json_exact_candidate_objects=jhist[(3,3,3)],
        manifest_legacy_basename_references=dict(manifest_matches),sqlite_bytes=sbytes,json_bytes=jbytes,json_nodes=nodes,
        budgets=dict(sqlite_bytes=sqlite_total,json_member_bytes=json_member,json_total_bytes=json_total,node_member=node_member,node_total=node_total,table_cap=TABLE_CAP),
        actual_head_link_validated=False,stage_validated=False,sex_validated=False,aggregate_only=True)

def self_test():
    with tempfile.TemporaryDirectory() as d:
        tmp=Path(d);db=tmp/"x.sqlite";con=sqlite3.connect(db)
        try:
            con.execute("CREATE TABLE exact_head ("+",".join(k+" TEXT" for k in KEYS+TRAITS+STATUS)+")")
            con.execute("CREATE TABLE partial (obs_id TEXT,photo_id TEXT)")
            con.execute("CREATE VIEW ignored AS SELECT * FROM exact_head")
            con.execute("CREATE VIRTUAL TABLE text_search USING fts5(content)")
            con.commit()
        finally:con.close()
        exact={k:"dummy" for k in REQUIRED}
        source=tmp/"test.zip"
        with ZipFile(source,"w") as z:
            z.write(db,"opaque-db")
            z.writestr("nested",json.dumps({"a":[exact,{"obs_id":"dummy"}]}))
            z.writestr("invalid","{invalid JSON")
            z.writestr("large",json.dumps({"x":"v"*3000}))
            z.writestr("nodes",json.dumps([{}]*200))
            z.writestr("text","arbitrary text")
        sha=hashlib.sha256(source.read_bytes()).hexdigest()
        a=inspect(source,tmp,sha,source.stat().st_size,json_member=2000,node_member=50)
        assert a["sqlite_exact_candidate_tables"]==1 and a["json_exact_candidate_objects"]==1
        assert a["sqlite_schema_status"]["ordinary_tables_inspected"]==2
        assert a["sqlite_schema_status"]["excluded_view"]==1 and a["sqlite_schema_status"]["excluded_virtual"]==1
        for k in ("json_parse_failed","json_member_byte_budget_skipped","json_node_budget_partial"):
            assert a["member_status"][k]==1
        assert not a["actual_head_link_validated"]
        assert all(set(x)=={"keys","traits","usability","objects","exact_candidate"} for x in a["json_coverage"]+a["sqlite_coverage"])
    print("PASS exact and partial schema, excluded virtual/view, malformed JSON and bounded coverage")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--source",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        assert a.source and a.out
        r=inspect(a.source,a.source.parent)
        a.out.parent.mkdir(parents=True,exist_ok=True)
        a.out.write_text(json.dumps(r,indent=2)+"\n")
        print(json.dumps(r,indent=2))
