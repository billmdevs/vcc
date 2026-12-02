"""Campaign CLI. Competition uploads remain explicit, separate actions."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import typer
app = typer.Typer(no_args_is_help=True)

@app.callback()
def main():
    """VCC 2026 reproducible local experiments."""

@app.command()
def campaign(context: str = "H1", work: Path = DATA_ROOT/"campaign/20260909",
             corpora: str = "replogle_k562_gwps", max_targets: int = 0):
    """Run disjoint-batch E00/E01 with the official six-metric scorer."""
    from vcc26.evalx.campaign import run_campaign
    run_campaign(context, work=work, corpora=corpora.split(','), max_targets=max_targets)

if __name__ == "__main__":
    app()
