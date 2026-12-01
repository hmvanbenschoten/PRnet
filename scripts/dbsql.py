"""Run a SQL statement against a Databricks SQL warehouse.

Reads SQL on stdin. With an argument, writes the result to that CSV; without
one, prints the first 60 rows. Used by the DILI label build to pull
revalia_external.ltkb.

  echo "SELECT ..." | python scripts/dbsql.py out.csv

Set DATABRICKS_WAREHOUSE_ID to use a warehouse other than the default below.
Requires the Databricks CLI to be installed and authenticated.
"""
import json, os, subprocess, sys, time

WH = os.environ.get("DATABRICKS_WAREHOUSE_ID", "1f10a8d1aa215bfa")

def run(sql, out=None):
    body = json.dumps({"statement": sql, "warehouse_id": WH, "wait_timeout": "50s",
                       "format": "JSON_ARRAY", "disposition": "INLINE"})
    p = subprocess.run(["databricks", "api", "post", "/api/2.0/sql/statements", "--json", body],
                       capture_output=True, text=True)
    if p.returncode != 0:
        print(p.stderr, file=sys.stderr); sys.exit(1)
    r = json.loads(p.stdout)
    sid = r["statement_id"]
    while r["status"]["state"] in ("PENDING", "RUNNING"):
        time.sleep(3)
        q = subprocess.run(["databricks", "api", "get", f"/api/2.0/sql/statements/{sid}"],
                           capture_output=True, text=True)
        r = json.loads(q.stdout)
    if r["status"]["state"] != "SUCCEEDED":
        print(json.dumps(r["status"], indent=2), file=sys.stderr); sys.exit(1)
    cols = [c["name"] for c in r["manifest"]["schema"]["columns"]]
    rows = r.get("result", {}).get("data_array", []) or []
    # follow external chunks if any
    total = r["manifest"].get("total_chunk_count", 1)
    for i in range(1, total):
        q = subprocess.run(["databricks", "api", "get",
                            f"/api/2.0/sql/statements/{sid}/result/chunks/{i}?row_offset=0"],
                           capture_output=True, text=True)
        rows += json.loads(q.stdout).get("data_array", []) or []
    return cols, rows

if __name__ == "__main__":
    sql = sys.stdin.read()
    cols, rows = run(sql)
    if len(sys.argv) > 1:
        import csv
        with open(sys.argv[1], "w", newline="") as f:
            w = csv.writer(f); w.writerow(cols); w.writerows(rows)
        print(f"wrote {len(rows)} rows x {len(cols)} cols -> {sys.argv[1]}")
    else:
        print("\t".join(cols))
        for r in rows[:60]:
            print("\t".join("" if v is None else str(v) for v in r))
        print(f"[{len(rows)} rows]")
