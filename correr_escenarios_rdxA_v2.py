#!/usr/bin/env python3
"""
correr_escenarios_rdxA.py
Corre los escenarios A, B y C con analisis_escenarios_v2.py y fusiona las tablas.

Escenarios:
  A (primario): 4 referencias H. pylori + 13 aislados filtrados (sin 10303, 10311, 10317)
  B           : 4 referencias H. pylori + los 16 aislados
  C           : 9 referencias (con especies no pylori) + los 16 aislados

Entradas (3 FASTA; version v2 acepta las lecturas crudas de Guerrero):
  REFS : CDS de referencia de KEGG (hpb, hpd, hpv, hhm, hsh, hail, hga, hgs; hpl puede ir en HPL)
  HPL  : CDS completo de hpl_HPB8_592 (plantilla de numeracion)
  GRO  : lecturas de Guerrero SIN alinear (complemento, ids tipo 10302_exp). El script llama a
         ventana_guerrero_v2.py para complementar, alinear a hpl y recortar a la ventana (codones 45-146).
         Con --ya-ventana se asume que GRO ya esta recortado.
  Los escenarios B y C necesitan los 16 aislados (10302-10317); si faltan, se omiten con aviso.

Salidas (en --outdir):
  tabla_A.csv, tabla_B.csv, tabla_C.csv, matriz_pdist_{A,B,C}.csv   (del script de escenarios)
  tabla_escenarios_final.csv   tabla fusionada, una columna por escenario
  tabla_S1.tex                 tabla del apendice (tab:s1) lista para \\input
  tabla_principal.tex          columnas del escenario A para la Tabla 1 (referencia)
  registro_escenarios.txt      comandos, versiones y salida de cada corrida

Uso:
  python correr_escenarios_rdxA.py REFS.fasta HPL.fasta GRO.fasta --outdir resultados
"""
import argparse, os, subprocess, sys, platform
import pandas as pd

ESC = [("A", ["--refs-set", "pylori", "--gro-set", "filtered"]),
       ("B", ["--refs-set", "pylori", "--gro-set", "all"]),
       ("C", ["--refs-set", "all", "--gro-set", "all"])]

def tex(s):
    s = str(s).replace("_", r"\_").replace("%", r"\%")
    return s.replace(" - ", " $-$ ")

def rango(s):
    """Intervalos a--, signos negativos como $-$ (formato LaTeX/MDPI)."""
    import re
    neg = lambda x: x.replace("-", "$-$")
    s = str(s)
    s = re.sub(r"(-?\d+\.\d+)-(-?\d+\.\d+)", lambda m: neg(m.group(1)) + "--" + neg(m.group(2)), s)
    return re.sub(r"^(-)(?=\d)", "$-$", s)

ESPERADOS = [str(i) for i in range(10302, 10318)]

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("refs"); ap.add_argument("hpl"); ap.add_argument("gro")
    ap.add_argument("--outdir", default="resultados")
    ap.add_argument("--script", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "analisis_escenarios_v2.py"))
    ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--perm", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--ya-ventana", action="store_true", help="GRO ya esta complementado y recortado a la ventana")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    refs, hpl, gro, script = (os.path.abspath(x) for x in (a.refs, a.hpl, a.gro, a.script))
    for f in (refs, hpl, gro, script):
        if not os.path.exists(f): sys.exit(f"No existe: {f}")
    if not a.ya_ventana:
        vent = os.path.join(os.path.dirname(script), "ventana_guerrero_v2.py")
        gro_v = os.path.join(a.outdir, "guerrero_ventana.fasta")
        r = subprocess.run([sys.executable, vent, hpl, gro, gro_v], capture_output=True, text=True)
        if r.returncode: sys.exit("Fallo la ventana:\n" + r.stderr)
        print(r.stderr); gro = os.path.abspath(gro_v)
    ids = [l[1:].split()[0] for l in open(gro) if l.startswith(">")]
    faltan = [i for i in ESPERADOS if i not in ids]
    log = [f"Python {platform.python_version()}  script={os.path.basename(script)}  boot={a.boot} perm={a.perm} seed={a.seed}"]
    corridos = []
    for tag, extra in ESC:
        if "all" in extra[extra.index("--gro-set")+1] and faltan:
            msg = f"Escenario {tag} OMITIDO: faltan los aislados {', '.join(faltan)}"
            print(msg); log.append(msg); continue
        corridos.append(tag)
        cmd = [sys.executable, script, refs, hpl, gro, *extra, "--tag", tag,
               "--boot", str(a.boot), "--perm", str(a.perm), "--seed", str(a.seed)]
        log.append("\n$ " + " ".join(cmd))
        r = subprocess.run(cmd, cwd=a.outdir, capture_output=True, text=True)
        log.append(r.stdout + r.stderr)
        if r.returncode: 
            open(os.path.join(a.outdir, "registro_escenarios.txt"), "w").write("\n".join(log))
            sys.exit(f"Fallo el escenario {tag}:\n{r.stderr}")
        print(f"Escenario {tag} listo")
    open(os.path.join(a.outdir, "registro_escenarios.txt"), "w").write("\n".join(log))

    # fusion
    dfs = [pd.read_csv(os.path.join(a.outdir, f"tabla_{t}.csv"), dtype=str) for t in corridos]
    fin = dfs[0]
    for d in dfs[1:]: fin = fin.merge(d, on="Statistic", how="left", sort=False)
    fin = fin.fillna("")
    fin.to_csv(os.path.join(a.outdir, "tabla_escenarios_final.csv"), index=False)

    # tabla S1 (LaTeX)
    L = [r"\begin{tabularx}{\textwidth}{l" + "C"*len(corridos) + "}", r"\toprule",
         r"\textbf{Statistic} & " + " & ".join(f"\\textbf{{Scenario {t}}}" for t in corridos) + r"\\", r"\midrule"]
    for _, row in fin.iterrows():
        nm = row["Statistic"].strip()
        pre = r"\quad " if row["Statistic"].startswith("  ") else ""
        vals = [rango(tex(row[t])) for t in corridos]
        L.append(pre + tex(nm).replace("theta\\_W", "$\\theta_W$") + " & " + " & ".join(vals) + r"\\")
    L += [r"\bottomrule", r"\end{tabularx}"]
    open(os.path.join(a.outdir, "tabla_S1.tex"), "w").write("\n".join(L) + "\n")
    fin[["Statistic", "A"]].to_csv(os.path.join(a.outdir, "tabla_principal.csv"), index=False)
    print(fin.to_string(index=False))
    print(f"\nListo. Revisa {a.outdir}/registro_escenarios.txt (Fst observado vs reportado y replicas indefinidas).")

if __name__ == "__main__":
    main()
