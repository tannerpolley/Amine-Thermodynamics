# Codex environment

Run `bash .codex/environments/setup.sh` to sync the locked development
environment and verify the installed Engine against the pinned wheel SHA-256.
The wheel path is declared in `pyproject.toml`; `uv.lock` records its hash.
