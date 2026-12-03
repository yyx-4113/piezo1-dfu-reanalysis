# ============================================================
# g5_00_parallel_fetch.py — G5 数据下载：并行分段 Range 下载器
# 背景：c0_fetch_range.py 单文件模式为串行分块（~80 KB/s），
#       1.1 GB 需数小时。本脚本把文件切成 N 段，每段独立线程
#       顺序拉取（段内仍用 c0 的 512KB 分块+短块重试校验），
#       最后拼接 + 总字节数断言。
# 段文件：GSE326622_RAW.tar.seg{i}，全部完成后拼接并删除段文件；
#       已存在的完整段文件会被复用（断点续传按段粒度）。
# 运行：python g5_00_parallel_fetch.py <url> <outfile> [n_seg]
# ============================================================
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

CHUNK = 512 * 1024
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326622/suppl/GSE326622_RAW.tar"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("../data/GSE326622_RAW.tar")
N_SEG = int(sys.argv[3]) if len(sys.argv) > 3 else 8


def request_range(url, start, end):
    req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.status, r.read()


def fetch_segment(url, seg_path, seg_start, seg_end):
    """拉取 [seg_start, seg_end]（闭区间）到 seg_path，断点续传按块。"""
    total_seg = seg_end - seg_start + 1
    pos_in_seg = 0
    if seg_path.exists():
        have = seg_path.stat().st_size
        if have == total_seg:
            return f"SKIP {seg_path.name} (complete)"
        if have < total_seg and have % CHUNK == 0:
            pos_in_seg = have  # 续传
        else:
            seg_path.write_bytes(b"")
    with open(seg_path, "ab") as fh:
        while pos_in_seg < total_seg:
            end = min(seg_start + pos_in_seg + CHUNK - 1, seg_end)
            expect = end - (seg_start + pos_in_seg) + 1
            for attempt in range(6):
                try:
                    status, data = request_range(url, seg_start + pos_in_seg, end)
                    if len(data) < expect:
                        raise RuntimeError(f"short chunk {len(data)}/{expect}")
                    fh.write(data[:expect])
                    fh.flush()
                    pos_in_seg += expect
                    break
                except Exception as e:
                    if attempt == 5:
                        raise
                    time.sleep(1 + attempt)
    return f"OK {seg_path.name} ({total_seg} bytes)"


def main():
    req = urllib.request.Request(URL, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as r:
        total = int(r.headers["Content-Length"])
    print(f"total {total} bytes, {N_SEG} segments", flush=True)
    seg_size = total // N_SEG
    jobs = []
    for i in range(N_SEG):
        s = i * seg_size
        e = (total - 1) if i == N_SEG - 1 else (s + seg_size - 1)
        jobs.append((s, e))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=N_SEG) as ex:
        futs = {ex.submit(fetch_segment, URL,
                          OUT.with_name(OUT.name + f".seg{i}"), s, e): i
                for i, (s, e) in enumerate(jobs)}
        for f in as_completed(futs):
            print(f.result(), flush=True)
    # 拼接
    with open(OUT.with_name(OUT.name + ".part"), "wb") as out:
        for i in range(N_SEG):
            seg = OUT.with_name(OUT.name + f".seg{i}")
            out.write(seg.read_bytes())
    if OUT.with_name(OUT.name + ".part").stat().st_size != total:
        raise SystemExit("size mismatch after concatenation")
    OUT.with_name(OUT.name + ".part").replace(OUT)
    for i in range(N_SEG):
        OUT.with_name(OUT.name + f".seg{i}").unlink(missing_ok=True)
    print(f"DONE {OUT} ({total} bytes) in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
