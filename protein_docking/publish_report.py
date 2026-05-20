"""Publish HTML report(s) to Cloudflare Pages.

First-time setup (run once):
    npx wrangler@latest login

Usage:
    pixi run python -m protein_docking.publish_report                       # all reports/*.html
    pixi run python -m protein_docking.publish_report reports/foo.html
    pixi run python -m protein_docking.publish_report --project-name=my-name reports/*.html

Output URL: https://<project-name>.pages.dev/
"""

from __future__ import annotations

from datetime import datetime
import html
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from loguru import logger
import typer

from protein_docking.config import REPORTS_DIR

app = typer.Typer(add_completion=False)

DEFAULT_PROJECT_NAME = "protein-docking-reports"
DEFAULT_REPORTS_DIR = REPORTS_DIR
WRANGLER = ["npx", "--yes", "wrangler@latest"]

_TITLE_RE = re.compile(r"<title>([^<]+)</title>", re.IGNORECASE)

_INDEX_TEMPLATE = """<!doctype html>
<html lang="zh-CN"><head>
<meta charset="utf-8">
<title>Protein Docking Reports</title>
<style>
  * {{ box-sizing: border-box; }}
  body {{ font-family: -apple-system, "PingFang SC", "Segoe UI", "Helvetica Neue", Arial, sans-serif;
         margin: 0; padding: 0; color: #222; background: #fafafa; line-height: 1.5; }}
  header {{ background: linear-gradient(135deg, #2c3e50 0%, #4a6572 100%); color: white;
           padding: 32px 40px; }}
  header h1 {{ margin: 0 0 6px 0; font-size: 26px; font-weight: 600; }}
  header .subtitle {{ opacity: 0.85; font-size: 13px; }}
  main {{ max-width: 900px; margin: 0 auto; padding: 32px 40px 60px; }}
  .card {{ display: block; background: white; border-radius: 8px; padding: 18px 22px;
          margin: 14px 0; box-shadow: 0 1px 3px rgba(0,0,0,0.08); text-decoration: none;
          color: inherit; transition: transform 0.1s, box-shadow 0.1s; border-left: 4px solid #4477AA; }}
  .card:hover {{ transform: translateX(4px); box-shadow: 0 3px 8px rgba(0,0,0,0.12); }}
  .card .title {{ font-size: 16px; font-weight: 600; color: #2c3e50; margin: 0; }}
  .card .meta {{ font-size: 12px; color: #888; margin-top: 4px; }}
  .card .arrow {{ float: right; color: #4477AA; font-weight: 600; }}
  .empty {{ text-align: center; color: #888; padding: 40px; font-style: italic; }}
  footer {{ text-align: center; color: #aaa; font-size: 12px; padding: 20px; }}
</style>
</head><body>
<header>
  <h1>Protein Docking Reports</h1>
  <div class="subtitle">{n_reports} report{plural} · last updated {now}</div>
</header>
<main>
{cards}
</main>
<footer>protein_docking | published via Cloudflare Pages</footer>
</body></html>
"""

_CARD_TEMPLATE = (
    '<a class="card" href="{href}">'
    '<span class="arrow">Open →</span>'
    '<div class="title">{title}</div>'
    '<div class="meta">Updated: {mtime}　·　{size}</div>'
    "</a>"
)


def _run(cmd: list[str], capture: bool = False) -> subprocess.CompletedProcess:
    """Run a subprocess; on capture=True return CompletedProcess with stdout text."""
    return subprocess.run(
        cmd,
        check=not capture,
        text=True,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.STDOUT if capture else None,
    )


def _extract_title(path: Path) -> str:
    try:
        m = _TITLE_RE.search(path.read_text(encoding="utf-8", errors="ignore"))
    except OSError:
        return path.stem
    return m.group(1).strip() if m else path.stem


def _format_size(num_bytes: int) -> str:
    if num_bytes >= 1024 * 1024:
        return f"{num_bytes / 1024 / 1024:.1f} MB"
    return f"{num_bytes / 1024:.1f} KB"


def _generate_index(deploy_dir: Path) -> int:
    """Render index.html linking to every sibling *.html. Returns card count."""
    htmls = sorted(p for p in deploy_dir.glob("*.html") if p.name != "index.html")
    if not htmls:
        cards_html = '<div class="empty">No reports published yet.</div>'
    else:
        cards_html = "\n".join(
            _CARD_TEMPLATE.format(
                href=html.escape(p.name),
                title=html.escape(_extract_title(p)),
                mtime=datetime.fromtimestamp(p.stat().st_mtime).strftime("%Y-%m-%d %H:%M"),
                size=_format_size(p.stat().st_size),
            )
            for p in htmls
        )
    page = _INDEX_TEMPLATE.format(
        n_reports=len(htmls),
        plural="s" if len(htmls) != 1 else "",
        now=datetime.now().strftime("%Y-%m-%d %H:%M"),
        cards=cards_html,
    )
    (deploy_dir / "index.html").write_text(page, encoding="utf-8")
    return len(htmls)


def _check_auth() -> None:
    """Accept either OAuth login or CLOUDFLARE_API_TOKEN env var."""
    if os.environ.get("CLOUDFLARE_API_TOKEN"):
        if not os.environ.get("CLOUDFLARE_ACCOUNT_ID"):
            logger.error("CLOUDFLARE_API_TOKEN set but CLOUDFLARE_ACCOUNT_ID missing.")
            raise typer.Exit(1)
        logger.info("      Using CLOUDFLARE_API_TOKEN from env.")
        return
    result = _run([*WRANGLER, "whoami"], capture=True)
    if "You are logged in" not in (result.stdout or ""):
        logger.error("Not logged in. Set CLOUDFLARE_API_TOKEN or run: npx wrangler@latest login")
        raise typer.Exit(1)


def _ensure_project(project_name: str) -> None:
    result = _run([*WRANGLER, "pages", "project", "list"], capture=True)
    pattern = re.compile(rf"\s{re.escape(project_name)}\s")
    if pattern.search(result.stdout or ""):
        logger.info("Pages project '{}' found, reusing.", project_name)
        return
    logger.info("Pages project '{}' not found, creating...", project_name)
    _run([*WRANGLER, "pages", "project", "create", project_name, "--production-branch=main"])


@app.command()
def main(
    files: list[Path] = typer.Argument(None, help="HTML files to publish (default: reports/*.html)"),
    project_name: str = typer.Option(DEFAULT_PROJECT_NAME, "--project-name"),
) -> None:
    # Resolve file list
    if not files:
        files = sorted(DEFAULT_REPORTS_DIR.glob("*.html"))
    if not files:
        logger.error("No HTML files to publish (reports/*.html is empty).")
        raise typer.Exit(1)
    for f in files:
        if not f.is_file():
            logger.error("File not found: {}", f)
            raise typer.Exit(1)

    logger.info("[1/4] Checking Cloudflare auth...")
    _check_auth()

    logger.info("[2/4] Ensuring Pages project '{}' exists...", project_name)
    _ensure_project(project_name)

    with tempfile.TemporaryDirectory(prefix="cf-publish-") as tmp:
        deploy_dir = Path(tmp)
        logger.info("[3/4] Staging {} HTML file(s)...", len(files))
        for f in files:
            shutil.copy2(f, deploy_dir / f.name)
            logger.info("      + {}", f.name)
        _generate_index(deploy_dir)

        logger.info("[4/4] Deploying to project '{}'...", project_name)
        _run([
            *WRANGLER, "pages", "deploy", str(deploy_dir),
            f"--project-name={project_name}", "--commit-dirty=true",
        ])
    logger.success("Published. URL: https://{}.pages.dev/", project_name)


if __name__ == "__main__":
    app()
