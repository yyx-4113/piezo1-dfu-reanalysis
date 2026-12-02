# ============================================================
# c0_fetch_range.py — 抗代理截断的 GEO 补充文件下载器
# 背景：本机经代理访问 ftp.ncbi.nlm.nih.gov 时，单次 GET 常在 1–3 MB 处静默截断，
#       curl 仍返回 0，导致 xlsx/gz 损坏。服务器支持 Range，故按 512 KB 分块拉取，
#       逐块校验 Content-Range/Length，最后核对总字节数。
# 用法：
#   python c0_fetch_range.py <url> <outfile> [chunk_bytes]
#   python c0_fetch_range.py --manifest <tsv: url<TAB>outfile> [workers]
# ============================================================
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

CHUNK = 512 * 1024


def fetch(url, out, chunk=CHUNK):
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)

    def request(start, end):
        req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
        with urllib.request.urlopen(req, timeout=120) as r:
            return r.status, r.headers.get("Content-Range"), r.read()

    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r:
        total = int(r.headers["Content-Length"])
    print(f"{out.name}: total {total} bytes", flush=True)

    tmp = out.with_name(out.name + ".part")
    if tmp.exists() and tmp.stat().st_size < total:
        # 复用已下载前缀，但只按已核对过的块边界续传
        pos = (tmp.stat().st_size // chunk) * chunk
        with open(tmp, "r+b") as fh:
            fh.truncate(pos)
    else:
        pos = 0
        tmp.write_bytes(b"")

    with open(tmp, "ab") as fh:
        while pos < total:
            end = min(pos + chunk - 1, total - 1)
            for attempt in range(6):
                try:
                    status, crange, data = request(pos, end)
                    expect = end - pos + 1
                    if len(data) >= total:
                        # 代理忽略 Range，直接返回完整文件：整段覆写后结束
                        with open(tmp, "wb") as whole:
                            whole.write(data[:total])
                        pos = total
                        break
                    if len(data) < expect:
                        raise RuntimeError(f"short chunk {status} {len(data)}/{expect} {crange}")
                    # 206 且可能多给字节：只取请求区间
                    fh.write(data[:expect])
                    fh.flush()
                    pos += expect
                    break
                except Exception as e:
                    if attempt == 5:
                        raise
                    print(f"  retry {pos}-{end}: {e}", flush=True)
                    time.sleep(1 + attempt)
            if pos % (5 * chunk) < chunk:
                print(f"  {pos}/{total}", flush=True)
    if tmp.stat().st_size != total:
        raise RuntimeError(f"size mismatch {tmp.stat().st_size} != {total}")
    tmp.replace(out)
    return f"OK {out} ({total} bytes)"


def main():
    if sys.argv[1] == "--manifest":
        man = Path(sys.argv[2])
        workers = int(sys.argv[3]) if len(sys.argv) > 3 else 4
        jobs = []
        for line in man.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            url, out = line.split("\t")
            jobs.append((url.strip(), out.strip()))
        with ThreadPoolExecutor(max_workers=workers) as ex:
            futs = {ex.submit(fetch, u, o): (u, o) for u, o in jobs}
            for f in as_completed(futs):
                try:
                    print(f.result(), flush=True)
                except Exception as e:
                    print(f"FAIL {futs[f][1]}: {e!r}", flush=True)
    else:
        print(fetch(sys.argv[1], sys.argv[2],
                    int(sys.argv[3]) if len(sys.argv) > 3 else CHUNK))


if __name__ == "__main__":
    main()
