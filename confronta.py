"""Confronta l'output con i riferimenti, calcola le statistiche dei tempi e
aggiunge una riga a risultati/tempi_<versione>.csv.
Uso (lo chiama misura.sh, da dentro risultati/<versione>/):
    python3 confronta.py <versione> <cartella riferimenti> <tempi.txt> <etichetta> <file.csv>
"""
import sys, os, glob, struct, csv, datetime
import numpy as np

ver, refdir, tempi, label, csvfile = sys.argv[1:6]
bits = ver.replace('omp', '')
dtype = 'float32' if bits == '32' else 'float64'
tol = 1e-5 if bits == '32' else 1e-9      # tolleranza sulla matrice Y


def carica(nome, tipo):
    with open(nome, 'rb') as f:
        n, d = struct.unpack('ii', f.read(8))
        return np.fromfile(f, dtype=tipo).reshape(n, d)


# ---- correttezza -------------------------------------------------------
fy = sorted(glob.glob(f'Y_{ver}_*.ds2'))
fl = sorted(glob.glob(f'labels_{ver}_*.ds2'))
if not fy or not fl:
    print('ERRORE: test.py non ha prodotto i file Y_* / labels_*')
    sys.exit(1)
rif_y = os.path.join(refdir, os.path.basename(fy[0]).replace(f'Y_{ver}_', f'Y_{bits}_'))
rif_l = os.path.join(refdir, os.path.basename(fl[0]).replace(f'labels_{ver}_', f'labels_{bits}_'))

senza_rif = not (os.path.exists(rif_y) and os.path.exists(rif_l))
if senza_rif:
    print('ATTENZIONE: per questo dataset/parametri non c\'e\' un riferimento: correttezza NON verificata.')
    diff, corretto = float('nan'), True
else:
    diff = float(np.abs(carica(fy[0], dtype) - carica(rif_y, dtype)).max())
    lab_ok = bool((carica(fl[0], 'int32') == carica(rif_l, 'int32')).all())
    corretto = diff < tol and lab_ok
    print(f'Correttezza: {"OK" if corretto else "ERRORE"}  '
          f'(max|Y-Yrif| = {diff:.2e}, tolleranza {tol:.0e}; etichette '
          f'{"identiche" if lab_ok else "DIVERSE"})')
if not corretto:
    print('Tempi NON registrati: correggete prima il codice.')
    sys.exit(2)

# ---- tempi -------------------------------------------------------------
t = np.loadtxt(tempi).reshape(-1, 2)
eig, km = t[:, 0], t[:, 1]
mn, med, mx = eig.min(), float(np.median(eig)), eig.max()
print(f'Tempo EIG su {len(eig)} esecuzioni: min {mn:.4f} s | mediana {med:.4f} s | max {mx:.4f} s'
      f'   (k-means mediana {np.median(km):.4f} s)')

if senza_rif:
    print('Tempi NON registrati nel CSV (senza riferimento non sono confrontabili con le altre righe).')
    sys.exit(0)

# ---- riga nel CSV con speedup rispetto alla prima riga e alla precedente --
# dataset e parametri di questa misura, ricavati dal nome dei file prodotti (+ T)
dataset = os.path.basename(fy[0])[len(f'Y_{ver}_'):-len('.ds2')] + '_T' + os.environ.get('T', '40')
righe = []
if os.path.exists(csvfile):
    with open(csvfile, newline='') as f:
        # gli speedup si calcolano solo rispetto a righe misurate sullo stesso dataset e con gli stessi parametri
        righe = [r for r in csv.DictReader(f) if r['dataset'] == dataset]
sp_base = float(righe[0]['mediana_s']) / med if righe else 1.0
sp_prec = float(righe[-1]['mediana_s']) / med if righe else 1.0
nuovo = not os.path.exists(csvfile)
with open(csvfile, 'a', newline='') as f:
    w = csv.writer(f)
    if nuovo:
        w.writerow(['data', 'versione', 'dataset', 'ottimizzazione', 'thread', 'esecuzioni', 'min_s',
                    'mediana_s', 'max_s', 'maxdiffY', 'speedup_vs_base', 'speedup_vs_prec'])
    w.writerow([datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), ver, dataset, label,
                os.environ.get('OMP_NUM_THREADS', '-'), len(eig), f'{mn:.4f}', f'{med:.4f}',
                f'{mx:.4f}', f'{diff:.2e}', f'{sp_base:.2f}', f'{sp_prec:.2f}'])
print(f'Speedup (mediane): {sp_base:.2f}x rispetto alla prima riga, {sp_prec:.2f}x rispetto alla precedente')
print(f'Riga aggiunta a risultati/{os.path.basename(csvfile)}')