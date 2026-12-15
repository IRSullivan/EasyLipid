"""Local Easylipid mzML interface and CLI. All data processing stays on this computer."""
from __future__ import annotations

import argparse
import csv
from contextlib import ExitStack
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
import json
from pathlib import Path
import secrets
import shutil
import sys
import tempfile
import threading
from urllib.parse import unquote,urlsplit
import webbrowser
import zlib

from ecn_rt import OUTLIER, RT_FIELDS
from primary_peaks import PRIMARY_FIELDS
from mzml_analysis import analyze,analyze_compact
from mzml_reader import MzML,ParquetReader,write_cache
from mzml_output import (FeatureSpool, PREVIEW_FILE_BYTES, PREVIEW_POINTS, ResultDownloads, copy_bytes,
                         encode, make_preview, write_result)

ROOT=Path(__file__).resolve().parent
DEFAULT_PORT=8765
MAX_UPLOAD=16*1024**3
MAX_CONFIG=1024**2
CSV_FIELDS=("sample_id","id","adduct_cluster_id","target_name","adduct","mz",
            "raw_rt","rt_start","rt_apex","rt_end","area","height","quantifier","ms2_count","flags","signal_id")


def open_run(path):
    return ParquetReader(path) if Path(path).suffix.lower()==".parquet" else MzML(path)


def write_features(result,path, *, raw=False):
    from mzml_output import IDENTIFIED_FIELDS

    identified = "identified_lipids" in result and not raw
    fields = IDENTIFIED_FIELDS if identified else CSV_FIELDS + ("has_ms2","extraction_source","fwhm_min",*RT_FIELDS)
    if not identified and "quantification" in result:
        from rplc_quant import QUANT_FIELDS
        fields += QUANT_FIELDS
    rows = result["identified_lipids"] if identified else (
        dict(f,ms2_count=f.get("ms2_count",len(f.get("ms2_scans",()))),
             flags=" | ".join(r["flag"] for r in f["flags"])) for f in result["features"])
    with Path(path).open("w",encoding="utf-8-sig",newline="") as file:
        table = csv.DictWriter(file,fieldnames=fields)
        table.writeheader()
        for row in rows:
            table.writerow({key:_csv_literal(row.get(key)) for key in fields})


def _csv_literal(value):
    if isinstance(value,list):
        value = ",".join(map(str,value))
    return "'"+value if isinstance(value,str) and value.lstrip().startswith(("=","+","-","@")) else value

def analyze_file(filename,targets,**options):
    with open_run(filename) as reader:
        return analyze(reader,targets,**options)


def _large_result(reader,path,targets,config):
    size=Path(getattr(reader,"path",path)).stat().st_size
    if size>=PREVIEW_FILE_BYTES:
        return True
    surveys=sum(scan.level==1 for scan in reader.scans)
    windows=sum(len(t["adducts"]) if isinstance(t.get("adducts"),list) else 1 if "mz" in t else 9
                for t in targets)
    quant=config.get("quantification")
    if isinstance(quant,dict):
        rows=quant.get("standards")
        windows+=len(rows)*4 if isinstance(rows,list) else str(quant.get("standards_text","")).count("\n")*4
    return surveys*windows>PREVIEW_POINTS


class LocalHandler(BaseHTTPRequestHandler):
    server_version="Easylipid"
    def _headers(self,status,length,content_type,attachment=None):
        self.send_response(status)
        self.send_header("Content-Type",content_type)
        self.send_header("Content-Length",str(length))
        self.send_header("Cache-Control","no-store")
        self.send_header("X-Content-Type-Options","nosniff")
        self.send_header("Referrer-Policy","no-referrer")
        if attachment:
            self.send_header("Content-Disposition",f'attachment; filename="{attachment}"')
        self.end_headers()

    def _respond(self,status,body,content_type="application/json; charset=utf-8"):
        try:
            self._headers(status,len(body),content_type)
            self.wfile.write(body)
        except (BrokenPipeError,ConnectionResetError,ConnectionAbortedError):
            pass

    def _send_file(self,source,length,attachment=None):
        try:
            self._headers(HTTPStatus.OK,length,"application/json; charset=utf-8",attachment)
            copy_bytes(source,self.wfile,length)
        except OSError:
            # The response may already be in progress. Never append an error JSON to it.
            self.close_connection=True

    def _json(self,status,obj):
        self._respond(status,encode(obj))

    def _get_result(self,route):
        parts=route.removeprefix("/api/results/").split("/")
        resource,feature=parts if len(parts)==2 else (parts[0],None)
        if len(parts)>2:
            self._json(HTTPStatus.NOT_FOUND,{"error":"分析结果不存在"})
            return
        with self.server.downloads.open(resource,feature) as output:
            if output is None:
                self._json(HTTPStatus.NOT_FOUND,{"error":"分析结果已过期，请重新运行"})
                return
            self._send_file(*output,attachment=None if feature else "Easylipid-mzml.json")

    def _allowed(self):
        host=self.headers.get("Host","")
        if host not in self.server.allowed_hosts:
            self._json(HTTPStatus.FORBIDDEN,{"error":"仅允许本地 Easylipid 页面"})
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
        if route.startswith("/api/results/"):
            self._get_result(route)
            return
        pages={"/":"Easylipid.html","/Easylipid.html":"Easylipid.html","/LipidMS.html":"Easylipid.html","/mzml":"mzml.html","/mzml-ui.js":"mzml-ui.js",
               "/rplc-standards.csv":"rplc-standards.csv","/pathway-export.js":"pathway-export.js"}
        if route not in pages:
            self._json(HTTPStatus.NOT_FOUND,{"error":"路径不存在"})
            return
        data=(ROOT/pages[route]).read_bytes()
        if route=="/mzml":
            data=data.replace(b"{{TOKEN}}",self.server.token.encode("ascii"))
        mime = {".js": "text/javascript", ".csv": "text/csv"}.get(Path(route).suffix, "text/html")
        self._respond(HTTPStatus.OK, data, mime + "; charset=utf-8")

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
            config_length = int(self.headers.get("X-LipidMS-Config-Length", "0"))
            if not 0 <= config_length <= MAX_CONFIG:
                raise ValueError("分析设置超过 1 MiB")
            n -= config_length
            if not 0 < n <= MAX_UPLOAD:
                raise ValueError("文件为空或超过单文件 16 GiB 上限")
            name=unquote(self.headers.get("X-LipidMS-Filename",""))
            suffix=next((fmt for fmt in (".mzml.gz",".mzml",".parquet") if name.lower().endswith(fmt)),None)
            if not suffix:
                raise ValueError("请选择 .mzML、.mzML.gz 或 Easylipid .parquet 文件")
            if config_length:
                config_bytes = self.rfile.read(config_length)
                if len(config_bytes) != config_length:
                    raise ValueError("分析设置传输中断")
                config = json.loads(config_bytes)
            else:
                config = json.loads(unquote(self.headers.get("X-LipidMS-Config", "")))
            if not isinstance(config,dict) or not isinstance(config.get("targets"),list):
                raise ValueError("缺少靶向目标")
            targets=config.pop("targets")
            include_quant_audit_csv=config.pop("include_quant_audit_csv",False)
            preview=config.pop("large_result_preview",False)
            if type(include_quant_audit_csv) is not bool or type(preview) is not bool:
                raise ValueError("分析导出选项须为布尔值")
            if len(targets)>128:
                raise ValueError("本地页面单次最多分析 128 个靶向目标，命令行可提交更大的目标库")
            config["sample_id"]=config.get("sample_id") or name
            self.server.downloads.close()
            with tempfile.TemporaryDirectory(prefix="lipidms-upload-") as temp:
                path=Path(temp)/("input"+suffix)
                if n > shutil.disk_usage(temp).free:
                    raise ValueError("临时磁盘空间不足，无法保存上传文件")
                with path.open("wb") as f:
                    while n:
                        block=self.rfile.read(min(n,1024*1024))
                        if not block:
                            raise ValueError("文件传输中断")
                        f.write(block);n-=len(block)
                self._analyze_upload(path,targets,config,preview,include_quant_audit_csv)
        except (ValueError,TypeError,KeyError,OSError,ImportError,zlib.error,EOFError) as error:
            self._json(HTTPStatus.BAD_REQUEST,{"error":str(error)})
        finally:
            self.server.job.release()


    def _analyze_upload(self,path,targets,config,preview,include_quant_audit_csv):
        with ExitStack() as resources:
            reader=resources.enter_context(open_run(path))
            large=_large_result(reader,path,targets,config)
            spool=None
            if large:
                staging=tempfile.TemporaryDirectory(prefix="easylipid-result-")
                cleanup=ExitStack()
                resources.enter_context(cleanup)
                cleanup.callback(staging.cleanup)
                spool=FeatureSpool(staging.name)
                resources.callback(spool.close)
                config["ms2_sink"]=spool.add
            result=resources.enter_context(analyze_compact(reader,targets,**config))
            if include_quant_audit_csv and "quantification" in result:
                from quant_audit import quant_audit_csv
                result["quant_audit_csv"]=quant_audit_csv(result)
            if not large:
                self._json(HTTPStatus.OK,result)
                return
            report=Path(staging.name)/"result.json"
            if preview:
                audit=result.pop("quant_audit_csv",None)
            write_result(result,report,feature_spool=spool)
            if preview:
                resource_id=self.server.downloads.publish(staging,spool.offsets)
                cleanup.pop_all()
                response=make_preview(result,resource_id)
                if audit is not None:
                    response["quant_audit_csv"]=audit
                self._json(HTTPStatus.OK,response)
            else:
                with report.open("rb") as source:
                    self._send_file(source,report.stat().st_size)


def serve(port=DEFAULT_PORT,open_browser=True):
    with ThreadingHTTPServer(("127.0.0.1",port),LocalHandler) as server:
        port=server.server_address[1]
        server.allowed_hosts={f"127.0.0.1:{port}",f"localhost:{port}"}
        server.token=secrets.token_urlsafe(24)
        server.job=threading.Lock()
        server.downloads=ResultDownloads()
        url=f"http://127.0.0.1:{port}/"
        print(f"Easylipid  {url}",flush=True)
        if open_browser:
            webbrowser.open(url)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            server.downloads.close()


def main():
    parser=argparse.ArgumentParser(description="Easylipid 本地 mzML 分析")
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
    run.add_argument("--quant-audit-csv",type=Path,help="导出 RPLC 积分、扣减和校准审计 CSV")
    run.add_argument("--cache",type=Path,help="首次写入，后续复用并验证源文件指纹")
    run.add_argument("--sample-id")
    run.add_argument("--ms1-ppm",type=float)
    run.add_argument("--ms2-ppm",type=float)
    run.add_argument("--min-height",type=float,default=0.)
    run.add_argument("--peak-picking-mode",choices=["ms2_triggered","ms1_all"],default="ms2_triggered")
    run.add_argument("--ms2-rt-tol-min",type=float,default=.03,help="MS2 RT 缓冲下限（分钟）")
    run.add_argument("--ms2-rt-tol-max",type=float,default=.10,help="MS2 RT 缓冲上限（分钟）")
    run.add_argument("--fallback-mode",choices=["EAD","CID","HCD"])
    run.add_argument("--polarity",choices=["positive","negative"],help="限制搜索离子模式")
    run.add_argument("--include-catalog",action="store_true")
    run.add_argument("--internal-standards", type=Path, help="RPLC 内标 CSV 或 JSON（使用加样后浓度）")
    run.add_argument("--no-type-i", action="store_true", help="关闭单同位素丰度还原")
    run.add_argument("--no-type-ii", action="store_true", help="关闭相邻双键同位素串峰扣减")
    run.add_argument("--no-identification", action="store_true", help="关闭 FCG 定性和异构体分配")
    from identification_fcg import DECONVOLUTION_MODES
    run.add_argument("--deconvolution-mode",choices=DECONVOLUTION_MODES)
    run.add_argument("--fcg-settings", type=Path, help="FCG 参数与响应标定 JSON")
    run.add_argument("--sum-adducts", action="store_true", help="合并同极性且共流出的加合离子")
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
                         min_height=args.min_height,fallback_mode=args.fallback_mode,
                         peak_picking_mode=args.peak_picking_mode,ms2_rt_tol_min=args.ms2_rt_tol_min,
                         ms2_rt_tol_max=args.ms2_rt_tol_max,
                         include_catalog=args.include_catalog,deconvolution_mode=args.deconvolution_mode,
                         polarity={"positive":1,"negative":-1}.get(args.polarity))
            options["identification"] = (False if args.no_identification else
                json.loads(args.fcg_settings.read_text(encoding="utf-8-sig")) if args.fcg_settings else True)
            if args.internal_standards:
                options["quantification"] = dict(standards_text=args.internal_standards.read_text(encoding="utf-8-sig"),
                                                 type_i=not args.no_type_i, type_ii=not args.no_type_ii,
                                                 sum_adducts=args.sum_adducts)
            destinations=[p.resolve() for p in (args.out,args.csv,args.quant_audit_csv) if p]
            sources={p.resolve() for p in (args.file,args.targets,args.cache,args.internal_standards,args.fcg_settings) if p}
            if any(p in sources for p in destinations) or len(set(destinations))!=len(destinations):
                raise ValueError("输出文件不得覆盖源数据、目标列表或缓存")
            if args.quant_audit_csv and not args.internal_standards:
                raise ValueError("--quant-audit-csv 需要 --internal-standards")
            if args.cache and args.cache.resolve() in {p.resolve() for p in (args.targets,args.internal_standards) if p}:
                raise ValueError("缓存路径不得覆盖目标列表或内标清单")
            with ExitStack() as resources:
                if args.cache:
                    if args.file.suffix.lower()==".parquet":
                        raise ValueError("--cache 需要原始 mzML 文件")
                    if not args.cache.exists():
                        with MzML(args.file) as reader:
                            write_cache(reader,args.cache)
                    reader=resources.enter_context(ParquetReader(args.cache,source=args.file))
                else:
                    reader=resources.enter_context(open_run(args.file))
                spool=None
                if _large_result(reader,args.cache or args.file,targets,options):
                    root=resources.enter_context(tempfile.TemporaryDirectory(prefix="easylipid-result-"))
                    spool=FeatureSpool(root)
                    resources.callback(spool.close)
                    options["ms2_sink"]=spool.add
                result=resources.enter_context(analyze_compact(reader,targets,**options))
                write_result(result,args.out,feature_spool=spool)
                if args.csv:
                    write_features(result,args.csv)
                if args.quant_audit_csv:
                    from quant_audit import quant_audit_csv
                    with args.quant_audit_csv.open("w",encoding="utf-8",newline="") as file:
                        file.write(quant_audit_csv(result))
            print(f'{len(result["features"])} features, {len(result["clusters"])} clusters')
    except (OSError,ValueError,TypeError,KeyError,ImportError,zlib.error,EOFError) as error:
        parser.error(str(error))


if __name__=="__main__":
    main()
