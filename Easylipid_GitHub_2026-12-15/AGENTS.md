## 1. Frontend Freeze Policy (Mandatory — Opt-In Only)

All frontend assets are **FROZEN by default**:

1. **Scope of Frozen Files**:
   - `index.html`, `style.css`, `app.js` (and any other `.html`, `.css`, `.js` assets);
   - Single-file offline HTML generator/packaging scripts;
   - Browser/UI end-to-end tests (e.g., Playwright/Selenium UI tests).
2. **Strict Default Skip Rule**:
   - In all future tasks (new algorithm development, bug fixes, refactoring, dependency updates, or code audits), **DO NOT inspect, read, lint, modify, or regenerate any frontend files**, and **DO NOT run slow browser/UI test suites** (run Python backend `pytest` unit/algorithm tests only).
   - **Exception**: Touch frontend files or UI tests **ONLY** when the user's prompt explicitly asks to update, fix, or inspect the frontend/UI.
3. **Backend Compatibility Rule**:
   - When adding or updating Python scientific modules, keep existing backend output fields backward-compatible so the frozen frontend continues to work without requiring UI edits.

---

## 2. Coding Style & Elegance Guardrails (Mandatory)

Write concise, idiomatic, Pythonic code. Eliminate defensive bloat while strictly preserving scientific quality gates:

1. **Validate Once at Boundaries, Trust Internals ("Parse, Don't Validate")**:
   - Validate external inputs (`.mzML` files, HTTP payloads, user configs) **once** at ingestion boundaries and normalize them into explicit `@dataclass` / `TypedDict` structures.
   - Inside core scientific modules (`ead.py`, `identification_fcg.py`, quantification), **trust internal data contracts**. Do NOT scatter defensive `isinstance()`, `hasattr()`, `getattr(x, "key", None)`, or redundant `if x is None` checks across internal functions.
2. **Fail Fast — No Broad Exception Swallowing**:
   - Never wrap internal pure-math or algorithm logic in broad `try ... except Exception:` blocks. Let internal bugs fail loudly during testing.
   - Only catch specific, expected exceptions at I/O boundaries (file parsing, solver non-convergence).
3. **Flat Control Flow & Small Functions**:
   - Use early returns (guard clauses) to keep indentation `<= 3` levels; eliminate `else` branches after `return`/`raise`.
   - Keep functions focused (`<= 45` lines). Extract repeated logic instead of copy-pasting blocks.
4. **Vectorized & Idiomatic Expressions**:
   - Prefer `numpy` / `scipy` vectorized array operations, list/dict comprehensions, and standard library idioms (`next()`, `any()`, `all()`, `pathlib.Path`) over verbose manual index loops and temporary accumulator lists.
5. **High-Signal Comments Only**:
   - Comment **why** (physical/chemical equations, mass spectrometry conventions, edge-case rationale), never **what** (do not narrate obvious syntax like `# loop over peaks`).
6. **Distinguish Domain Gates from Code Bloat**:
   - Never remove scientific domain guardrails (e.g., `Acquisition_Truncated`, `FWHM_Undersampled`, `Type-II` donor interference checks, LSI confidence downgrade gates, `<= 0.0001 Da` precision rules) in the name of brevity.

---

## 3. Open-Source Reuse First (Do Not Reinvent the Wheel)

Before writing any non-trivial algorithm, parser, graph routine, statistical test, or numerical solver from scratch:

1. **Search GitHub & PyPI First**:
   - Search GitHub and the Python open-source ecosystem (`scipy`, `scikit-learn`, `networkx`, `cvxpy`, `pyteomics`, `matchms`, `statsmodels`, etc.) for mature, well-maintained libraries or verified reference implementations that already solve the task.
2. **Reuse Proven Implementations Directly**:
   - Whenever a reliable, lightweight open-source library or function exists, **import and call it directly** instead of writing custom low-level boilerplate from scratch.
   - Write custom code **only** for Easylipid's core mass spectrometry / lipidomics domain logic (e.g., elemental composition vectors, EAD fragmentation rules, domain quality gates) that general libraries do not provide.
3. **Dependency Hygiene**:
   - Check `requirements.txt` and currently installed packages first; when introducing a new third-party library, prefer lightweight packages with prebuilt wheels and record it in `requirements.txt`.
