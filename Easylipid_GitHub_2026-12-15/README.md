# Easylipid

Easylipid is a local lipid mass calculator and a targeted LC–MS/MS analysis tool. The standalone calculator computes exact masses and theoretical fragments. The Python application analyzes DDA mzML data, extracts chromatographic features, annotates lipids, and supports RPLC quantification with internal standards.

The EAD workflow can use scan-traceable fragment evidence and calibrated response profiles to estimate coeluting isomer fractions. The repository includes synthetic verification data and comparison modes. Experimental accuracy depends on the acquisition conditions and calibration.

## Quick start

- **Offline calculator** — Open [Easylipid.html](Easylipid.html) in a modern browser.
- **Local mzML analysis** — Create a Python 3.13 virtual environment, install the dependencies, and start the local server.

    ```text
    python -m venv .venv
    ```

    Activate it with `.\.venv\Scripts\Activate.ps1` in Windows PowerShell or `source .venv/bin/activate` on macOS or Linux.

    ```text
    python -m pip install -r requirements.txt
    python mzml_local.py serve
    ```

    Open [the local analysis page](http://127.0.0.1:8765/mzml). On Windows, [Start-Easylipid.cmd](Start-Easylipid.cmd) also starts the server after dependencies are installed.

## Run a supplied example

```text
python mzml_local.py analyze tests/benchmark_ead_hcd.mzML --targets tests/benchmark_targets.json --out result.json --csv features.csv
```

The `tests/` directory contains synthetic mzML fixtures and tests. Run `python -m pytest` from the repository root. The offline calculator is generated with `python build.py`.

See the [Chinese user guide](README.txt) for input formats, calibration and export details.

## 中文快速入口

打开 [Easylipid.html](Easylipid.html) 即可离线计算。需要处理 mzML 时请先启动 Python 本地服务，详见 [中文版使用手册](README.txt)。
