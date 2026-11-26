from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_PATH = BASE_DIR / "data" / "catalogo_stelle.csv"
FIGURES_DIR = BASE_DIR / "figures"


def diagnostica_errore_parallasse(
    csv_path: Path,
    col_parallasse_mas: str = "parallax",
    col_err_parallasse_mas: str = "parallax_error",
    soglia_proposta: float = 0.2,
    out_path: Path = FIGURES_DIR / "diagnostica_err_rel_parallasse.png",
) -> None:
    """Mostra distribuzione di err_rel_plx (lineare e log) e quota di stelle sotto soglia."""
    df = pd.read_csv(csv_path)
    df = df.dropna(subset=[col_parallasse_mas, col_err_parallasse_mas]).copy()

    valide_pos = (
        np.isfinite(df[col_parallasse_mas])
        & np.isfinite(df[col_err_parallasse_mas])
        & (df[col_parallasse_mas] > 0)
        & (df[col_err_parallasse_mas] > 0)
    )
    err_rel = (
        df.loc[valide_pos, col_err_parallasse_mas]
        / df.loc[valide_pos, col_parallasse_mas]
    )
    err_rel = err_rel[np.isfinite(err_rel) & (err_rel > 0)]

    if err_rel.empty:
        print("Nessuna riga valida con parallasse ed errore positivi per la diagnostica.")
        return

    n_tot_iniziale = len(df)
    n_plx_pos = len(err_rel)
    n_sotto_soglia = int((err_rel <= soglia_proposta).sum())
    pct_su_pos = 100.0 * n_sotto_soglia / n_plx_pos
    pct_su_tot = 100.0 * n_sotto_soglia / n_tot_iniziale if n_tot_iniziale > 0 else 0.0

    print(
        f"Totale righe: {n_tot_iniziale} | plx > 0 valide: {n_plx_pos} | "
        f"err_rel <= {soglia_proposta}: {n_sotto_soglia} "
        f"({pct_su_pos:.1f}% su plx > 0, {pct_su_tot:.1f}% sul totale)"
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    tetto_lineare = max(1.0, soglia_proposta * 5.0)
    campione_lin = err_rel[err_rel <= tetto_lineare]
    axes[0].hist(campione_lin, bins=40, edgecolor="white", linewidth=0.5, alpha=0.85)
    axes[0].axvline(
        soglia_proposta,
        color="crimson",
        linestyle="--",
        linewidth=1.8,
        label=f"Soglia = {soglia_proposta} ({pct_su_pos:.1f}%)",
    )
    axes[0].set_xlim(0, tetto_lineare)
    axes[0].set_xlabel(r"Errore relativo $\sigma_\varpi / \varpi$")
    axes[0].set_ylabel("Numero di stelle")
    axes[0].set_title(f"Zoom lineare (0 – {tetto_lineare:.1f})")
    axes[0].grid(True, linestyle="--", alpha=0.35)
    axes[0].legend()

    bins_log = np.logspace(
        np.floor(np.log10(err_rel.min())),
        np.ceil(np.log10(err_rel.max())),
        45,
    )
    axes[1].hist(err_rel, bins=bins_log, edgecolor="white", linewidth=0.5, alpha=0.85)
    axes[1].axvline(
        soglia_proposta,
        color="crimson",
        linestyle="--",
        linewidth=1.8,
        label=f"Soglia = {soglia_proposta}",
    )
    axes[1].set_xscale("log")
    axes[1].set_xlabel(r"Errore relativo $\sigma_\varpi / \varpi$ (scala log)")
    axes[1].set_ylabel("Numero di stelle")
    axes[1].set_title("Intero intervallo (scala logaritmica)")
    axes[1].grid(True, which="both", linestyle="--", alpha=0.3)
    axes[1].legend()

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Grafico diagnostico salvato in: {out_path}")


def carica_e_calcola_mag_assoluta(
    csv_path: Path,
    col_colore: str = "bp_rp",
    col_mag_app: str = "phot_g_mean_mag",
    col_parallasse_mas: str = "parallax",
    col_err_parallasse_mas: str = "parallax_error",
    max_err_rel_plx: float = 0.2,
) -> pd.DataFrame:
    """Filtra parallassi dubbie e calcola distanza (pc) e magnitudine assoluta."""
    df = pd.read_csv(csv_path)
    iniziali = len(df)

    colonne = [col_colore, col_mag_app, col_parallasse_mas, col_err_parallasse_mas]
    df = df.dropna(subset=colonne).copy()

    err_rel_plx = df[col_err_parallasse_mas] / df[col_parallasse_mas]

    maschera = (
        np.isfinite(df[col_colore])
        & np.isfinite(df[col_mag_app])
        & np.isfinite(df[col_parallasse_mas])
        & np.isfinite(df[col_err_parallasse_mas])
        & (df[col_parallasse_mas] > 0)
        & (df[col_err_parallasse_mas] > 0)
        & (err_rel_plx > 0)
        & (err_rel_plx <= max_err_rel_plx)
    )

    pulito = df.loc[maschera].copy().reset_index(drop=True)
    pulito["err_rel_plx"] = pulito[col_err_parallasse_mas] / pulito[col_parallasse_mas]
    pulito["distanza_pc"] = 1000.0 / pulito[col_parallasse_mas]
    pulito["abs_mag"] = pulito[col_mag_app] - 5.0 * np.log10(pulito["distanza_pc"]) + 5.0
    pulito["err_abs_mag_plx"] = (5.0 / np.log(10.0)) * pulito["err_rel_plx"]

    print(
        f"Righe iniziali: {iniziali} | Valide: {len(pulito)} | "
        f"Scartate: {iniziali - len(pulito)} (soglia err_rel_plx <= {max_err_rel_plx})"
    )
    return pulito


def plot_diagramma_cm(
    df: pd.DataFrame,
    col_colore: str = "bp_rp",
    col_mag_ass: str = "abs_mag",
    out_path: Path = FIGURES_DIR / "diagramma_colore_magnitudine_assoluta.png",
) -> None:
    """Salva il diagramma colore-magnitudine assoluta con asse delle magnitudini invertito."""
    out_path.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(
        df[col_colore],
        df[col_mag_ass],
        s=8,
        alpha=0.5,
        edgecolors="none",
    )

    ax.invert_yaxis()
    ax.set_xlabel("Indice di colore (es. BP - RP)")
    ax.set_ylabel("Magnitudine assoluta calcolata (mag)")
    ax.set_title("Diagramma Colore–Magnitudine Assoluta (parallassi filtrate)")
    ax.grid(True, linestyle="--", alpha=0.35)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Grafico salvato in: {out_path}")


if __name__ == "__main__":
    soglia_scelta = 0.2

    if DATA_PATH.exists():
        diagnostica_errore_parallasse(DATA_PATH, soglia_proposta=soglia_scelta)
        dati_elaborati = carica_e_calcola_mag_assoluta(
            DATA_PATH, max_err_rel_plx=soglia_scelta
        )
        plot_diagramma_cm(dati_elaborati)
    else:
        print(f"File non trovato: {DATA_PATH}. Inserisci un CSV in {DATA_PATH.parent}/.")
        