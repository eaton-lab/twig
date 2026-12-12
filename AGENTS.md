# AI Coding Agent Instructions

This document defines the standards and workflows for all AI-generated code and documentation in this repository.

## 1. Documentation Standards
All **user-exposed functions** must include comprehensive docstrings.
* **Style:** Use **Black-compatible** formatting.
* **Format:** Follow PEP 257. Include Args, Returns, and Raises sections. Format numpy-style.
* **Scope:** Public APIs require docstrings; internal helpers require them only if logic is non-trivial.

## 2. Linting and Formatting
* **Linter/Formatter:** Use **Ruff** for all linting, sorting imports, and formatting.
* **Command:** Run `ruff check --fix` and `ruff format` before submitting changes.
* **Function Signature Type Hints:** Function signatures may span multiple lines, but keep each parameter and its type hint on the same line. Do not split a single parameter’s type annotation across lines. If needed, use a targeted `# noqa: E501` on that parameter line.

## 3. Code Clarity & Inline Comments
* **Complex Logic:** You **must** include inline comments when inserting complex blocks (e.g., bitwise operations, dense math, or multi-step transformations).
* **Intent:** Focus comments on the "why" rather than the "what."

## 4. Verification Checklist
- [ ] Public functions documented?
- [ ] Ruff linting/formatting passed?
- [ ] Complex blocks annotated?

## Development installations

Use the editable Twig checkout installed in the active Conda environment
(`twig` locally, `twig-dev` on brain and Burg). Before editing or testing,
verify that `python -c "import twig; print(twig.__file__)"` points inside
this checkout and that `command -v twig` resolves inside `$CONDA_PREFIX/bin`.
Keep PYTHONPATH unset. Synchronize changes through Git. Do not run from
staged source copies or patch site-packages directly.
