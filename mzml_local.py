"""Local LipidMS mzML interface and CLI. All data processing stays on this computer."""
from __future__ import annotations

import argparse
import csv
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
import json
from pathlib import Path
import secrets
import sys
import tempfile
import threading
from urllib.parse import unquote,urlsplit
import webbrowser
import zlib

from mzml_analysis import analyze
from mzml_reader import MzML,ParquetReader,write_cache

ROOT=Path(__file__).resolve().parent
DEFAULT_PORT=8765
MAX_UPLOAD=16*1024**3
CSV_FIELDS=("sample_id","id","adduct_cluster_id","target_name","lipid_name","evidence_level","adduct","mz",
            "raw_rt","aligned_rt","rt_start","rt_apex","rt_end","area","height","quantifier","ms2_count","flags")


def open_run(path):
    return ParquetReader(path) if Path(path).suffix.lower()==".parquet" else MzML(path)


def write_features(result,path):
    with Path(path).open("w",encoding="utf-8-sig",newline="") as file:
        table=csv.DictWriter(file,fieldnames=CSV_FIELDS,extrasaction="ignore")
        table.writeheader()
        for f in result["features"]:
            row=dict(f,ms2_count=len(f["ms2_scans"]),flags=" | ".join(r["flag"] for r in f["flags"]))
            for name in ("sample_id","target_name","lipid_name"):
                if isinstance(row.get(name),str) and row[name].lstrip().startswith(("=","+","-","@")):
                    row[name]="'"+row[name]
            table.writerow(row)


def analyze_file(filename,targets,**options):
    with open_run(filename) as reader:
        return analyze(reader,targets,**options)


class LocalHandler(BaseHTTPRequestHandler):
    server_version="LipidMS"
    def _respond(self,status,body,content_type="application/json; charset=utf-8"):
        self.send_response(status)
        self.send_header("Content-Type",content_type)
        self.send_header("Content-Length",str(len(body)))
        self.send_header("Cache-Control","no-store")
        self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Referrer-Policy","no-referrer")
        self.end_headers()
        try:
            self.wfile.write(body)
        except (BrokenPipeError,ConnectionResetError):
            pass

    def _json(self,status,obj):
        self._respond(status,json.dumps(obj,ensure_ascii=False,allow_nan=False,separators=(",",":")).encode("utf-8"))

    def _allowed(self):
        host=self.headers.get("Host","")
        if host not in self.server.allowed_hosts:
            self._json(HTTPStatus.FORBIDDEN,{"error":"仅允许本地 LipidMS 页面"})
            return False
        origin=self.headers.get("Origin")
        if origin and origin!=f"http://{host}":
            self._json(HTTPStatus.FORBIDDEN,{"error":"此接口仅接受同源请求"})
            return False
        return True

    def do_GET(self):
        if not self._allowed():
            return
        route=urlsplit(self.path).path
        pages={"/":"LipidMS.html","/LipidMS.html":"LipidMS.html","/mzml":"mzml.html","/mzml-ui.js":"mzml-ui.js"}
        if route not in pages:
            self._json(HTTPStatus.NOT_FOUND,{"error":"路径不存在"})
            return
        data=(ROOT/pages[route]).read_bytes()
        if route=="/mzml":
            data=data.replace(b"{{TOKEN}}",self.server.token.encode("ascii"))
        self._respond(HTTPStatus.OK,data,"text/javascript; charset=utf-8" if route.endswith(".js") else "text/html; charset=utf-8")

    def do_POST(self):
        if not self._allowed():
            return
        if self.path!="/api/mzml":
            self._json(HTTPStatus.NOT_FOUND,{"error":"路径不存在"})
            return
        if not secrets.compare_digest(self.headers.get("X-LipidMS-Token",""),self.server.token):
            self._json(HTTPStatus.FORBIDDEN,{"error":"请从本地 LipidMS 页面发起分析"})
            return
        if not self.server.job.acquire(False):
            self._json(HTTPStatus.SERVICE_UNAVAILABLE,{"error":"已有文件正在分析，请完成后重试"})
            return
        try:
            n=int(self.headers.get("Content-Length","0"))
            if not 0<n<=MAX_UPLOAD:
                raise ValueError("文件为空或超过单文件 16 GiB 上限")
            name=unquote(self.headers.get("X-LipidMS-Filename",""))
            suffix=next((fmt for fmt in (".mzml.gz",".mzml",".parquet") if name.lower().endswith(fmt)),None)
            if not suffix:
                raise ValueError("请选择 .mzML、.mzML.gz 或 LipidMS .parquet 文件")
            config=json.loads(unquote(self.headers.get("X-LipidMS-Config","")))
            if not isinstance(config,dict) or not isinstance(config.get("targets"),list):
                raise ValueError("缺少靶向目标")
            targets=config.pop("targets")
            if len(targets)>128:
                raise ValueError("本地页面单次最多分析 128 个靶向目标，命令行可提交更大的目标库")
            config["sample_id"]=config.get("sample_id") or name
            with tempfile.TemporaryDirectory(prefix="lipidms-upload-") as temp:
                path=Path(temp)/("input"+suffix)
                with path.open("wb") as f:
                    while n:
                        block=self.rfile.read(min(n,1024*1024))
                        if not block:
                            raise ValueError("文件传输中断")
                        f.write(block);n-=len(block)
                result=analyze_file(path,targets,**config)
            self._json(HTTPStatus.OK,result)
        except (ValueError,TypeError,KeyError,OSError,ImportError,zlib.error,EOFError) as error:
            self._json(HTTPStatus.BAD_REQUEST,{"error":str(error)})
        finally:
            self.server.job.release()


def serve(port=DEFAULT_PORT,open_browser=True):
    with ThreadingHTTPServer(("127.0.0.1",port),LocalHandler) as server:
        port=server.server_address[1]
        server.allowed_hosts={f"127.0.0.1:{port}",f"localhost:{port}"}
        server.token=secrets.token_urlsafe(24)
        server.job=threading.Lock()
        url=f"http://127.0.0.1:{port}/"
        print(f"LipidMS  {url}",flush=True)
        if open_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


def main():
    parser=argparse.ArgumentParser(description="LipidMS 本地 mzML 分析")
    commands=parser.add_subparsers(dest="command",required=True)
    server=commands.add_parser("serve",help="启动本地网页")
    server.add_argument("--port",type=int,default=DEFAULT_PORT)
    server.add_argument("--no-browser",action="store_true")
    index=commands.add_parser("catalog",help="只读取扫描元数据")
    index.add_argument("file",type=Path)
    cache=commands.add_parser("cache",help="将质心数据写入 Parquet")
    cache.add_argument("file",type=Path)
    cache.add_argument("output",type=Path)
    run=commands.add_parser("analyze",help="分析单个文件")
    run.add_argument("file",type=Path)
    run.add_argument("--targets",type=Path,required=True)
    run.add_argument("--out",type=Path,required=True)
    run.add_argument("--csv",type=Path)
    run.add_argument("--cache",type=Path,help="首次写入，后续复用并验证源文件指纹")
    run.add_argument("--sample-id")
    run.add_argument("--ms1-ppm",type=float)
    run.add_argument("--ms2-ppm",type=float)
    run.add_argument("--min-height",type=float,default=0.)
    run.add_argument("--dia-width",type=float,default=3.)
    run.add_argument("--fallback-mode",choices=["EAD","CID","HCD"])
    run.add_argument("--search",choices=["targeted","reverse"],default="targeted")
    run.add_argument("--include-catalog",action="store_true")
    args=parser.parse_args()
    try:
        if args.command=="serve":
            serve(args.port,not args.no_browser)
        elif args.command=="catalog":
            from dataclasses import asdict
            from mzml_analysis import ScanTopology
            with open_run(args.file) as reader:
                output=dict(metadata=reader.metadata,scans=[asdict(s) for s in reader.scans],
                            topology=ScanTopology(reader.scans).data(),decoded_scans=reader.decoded_scans)
                sys.stdout.reconfigure(encoding="utf-8")
                print(json.dumps(output,ensure_ascii=False))
        elif args.command=="cache":
            with MzML(args.file) as reader:
                write_cache(reader,args.output)
        else:
            targets=json.loads(args.targets.read_text(encoding="utf-8-sig"))
            if isinstance(targets,dict):
                targets=targets["targets"]
            options=dict(sample_id=args.sample_id or args.file.name,ms1_ppm=args.ms1_ppm,ms2_ppm=args.ms2_ppm,
                         min_height=args.min_height,dia_width=args.dia_width,fallback_mode=args.fallback_mode,
                         search=args.search,include_catalog=args.include_catalog)
            if args.cache:
                if args.file.suffix.lower()==".parquet":
                    raise ValueError("--cache 需要原始 mzML 文件")
                if not args.cache.exists():
                    with MzML(args.file) as reader:
                        write_cache(reader,args.cache)
                with ParquetReader(args.cache,source=args.file) as reader:
                    result=analyze(reader,targets,**options)
            else:
                result=analyze_file(args.file,targets,**options)
            destinations=[p.resolve() for p in (args.out,args.csv) if p]
            sources={p.resolve() for p in (args.file,args.targets,args.cache) if p}
            if any(p in sources for p in destinations) or len(set(destinations))!=len(destinations):
                raise ValueError("输出文件不得覆盖源数据、目标列表或缓存")
            args.out.write_text(json.dumps(result,ensure_ascii=False,allow_nan=False),encoding="utf-8")
            if args.csv:
                write_features(result,args.csv)
            print(f'{len(result["features"])} features, {len(result["clusters"])} clusters')
    except (OSError,ValueError,TypeError,KeyError,ImportError,zlib.error,EOFError) as error:
        parser.error(str(error))


if __name__=="__main__":
    main()
