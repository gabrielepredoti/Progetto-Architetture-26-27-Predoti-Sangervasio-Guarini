# Guida ai test e alle misure

Dec 12, 2026

Questa guida usa solo ciò che c'è già nella cartella del progetto (`test.py`, i dataset e i file di riferimento), più due piccoli script in appendice. Ogni componente segue la propria sezione (32, 64 o 64 omp); la preparazione qui sotto è uguale per tutti e si fa una volta sola.

## Prima di iniziare

**Requisiti** (Linux): `nasm`, `gcc`, `python3` con gli header di sviluppo, e i pacchetti Python `numpy`, `scikit-learn` e `setuptools`.

```bash
sudo apt install nasm gcc python3 python3-dev python3-pip python3-venv git
python3 -m venv ~/venv
source ~/venv/bin/activate
pip install numpy scikit-learn setuptools
```

Su Ubuntu recenti il semplice `pip install` fuori da un ambiente virtuale dà errore: per questo si usa `venv`. Ogni volta che aprite un nuovo terminale, rieseguite `source ~/venv/bin/activate` prima di usare gli script. **Su Windows** il progetto non gira in modo nativo: seguite la sezione "Su Windows: WSL2" qui sotto.

**La cartella radice** è quella che contiene `test.py`, i file `dataset-n2000xD64-c16-32.ds2` e `-64.ds2`, i file `Y_*.ds2` e `labels_*.ds2` e la cartella `ProgettoGruppoX`. Tutti i comandi della guida partono da lì.

**Cosa sono i file di riferimento.** `Y_32_...`, `Y_64_...`, `labels_32_...` e `labels_64_...` sono i risultati corretti per quel dataset con **c = 16 e T = 40**. Con altri parametri non valgono. Il codice di partenza li riproduce: in double la matrice Y coincide a \~1e-15, in float a \~5e-7, e le etichette sono identiche.

**Attenzione.** `test.py` salva `Y_*` e `labels_*` nella cartella in cui lo lanci, con gli stessi nomi dei riferimenti. Lanciato nella radice li sovrascrive. Gli script dell'appendice lo eseguono in `risultati/<versione>/` e tengono una copia dei riferimenti in `riferimenti/`. Se li avete già sovrascritti, `git checkout -- Y_32_size-2000x64_c-16.ds2 Y_64_size-2000x64_c-16.ds2 labels_32_size-2000x64_c-16.ds2 labels_64_size-2000x64_c-16.ds2` li ripristina, perché sono nel repository.

**Setup una tantum**

1. Copiate `misura.sh` e `confronta.py` (appendice) nella cartella radice.
2. Rendete eseguibile lo script: `chmod +x misura.sh`.
3. Fate un primo giro di prova senza modifiche: `./misura.sh 32 "base"` (o `64`, `64omp`). Se tutto torna, avete anche la riga di partenza della vostra tabella.

## Su Windows: WSL2

Il progetto assembla con `nasm -f elf64` e linka con `-z noexecstack`, quindi serve Linux. Su Windows si usa WSL2 (Ubuntu dentro Windows): il `gcc` e il `python3` installati in Windows non servono. Dentro WSL tutto il resto della guida vale senza modifiche.

1. In PowerShell come amministratore: `wsl --install`, poi riavviate il PC. Al riavvio si apre Ubuntu e chiede nome utente e password.
2. In Ubuntu eseguite i comandi della sezione "Requisiti" (apt, `venv`, pip).
3. **Tenete il progetto nel filesystem di Linux**, ad esempio in `~/progetto`, facendo il `git clone` direttamente da Ubuntu. Non usate `/mnt/c/...`: `chmod +x` non funziona bene e le misure sono più lente e meno stabili.
4. Se `./misura.sh` dà `bad interpreter: /bin/bash^M`, il file ha i fine riga di Windows: `sed -i 's/\r$//' misura.sh`.
5. Per modificare il codice potete usare VS Code con l'estensione WSL: da Ubuntu, nella cartella del progetto, `code .`.

WSL2 è una macchina virtuale: i tempi vanno bene per confrontare le vostre versioni tra loro, purché misuriate sempre nello stesso ambiente. Per tutte le righe di una tabella usate quindi sempre WSL, mai Windows nativo o un altro computer.

## Il ciclo da ripetere a ogni ottimizzazione

Per ogni modifica basta un comando, `./misura.sh <versione> "<etichetta>"`, che compila, esegue, controlla il risultato e registra i tempi. Il resto del ciclo è decidere se tenere la modifica.

1. **Salvate lo stato prima di toccare il codice**, così potete sempre tornare indietro: `git add -A && git commit -m "prima di: unrolling x4"`.
2. **Fate una sola ottimizzazione per volta**, solo nei file della vostra cartella (`src/32`, `src/64` o `src/64omp`). Una modifica per misura rende il confronto leggibile nella relazione.
3. **Lanciate la misura** dalla cartella radice, con un'etichetta che descrive l'ottimizzazione: `./misura.sh 32 "unrolling x4"`.
4. **Leggete la correttezza.** Se compare `ERRORE`, i tempi non vengono registrati: correggete e rilanciate. Con `OK` la matrice Y coincide con il riferimento entro la tolleranza e le etichette sono identiche.
5. **Leggete i tempi.** Contano la **mediana** e il **min** del tempo EIG, cioè la parte in C/assembly oggetto del confronto. Lo script stampa anche lo speedup rispetto alla riga di partenza e a quella precedente.
6. **Fissate il risultato**: `git add -A && git commit -m "unrolling x4: EIG 0.1042 s (mediana)"`. Se la modifica peggiora i tempi, tenete comunque la riga: nella relazione è un dato utile, e potete tornare indietro con git.

La prima volta lanciate `./misura.sh <versione> "base"` sul codice di partenza: quella riga è il termine di confronto di tutte le successive.

**Regole per misure confrontabili**

- Stesso computer e stessi parametri (c, T, I, dataset) per tutte le righe di una tabella. Cambiato computer? Rifate anche la riga "base".
- Chiudete browser e programmi pesanti, e collegate il portatile all'alimentazione.
- Usate la mediana, non una singola esecuzione: la prima può essere più lenta delle altre.
- Non confrontate tempi di persone diverse: ognuno confronta le proprie versioni sulla propria macchina.

**Parametri opzionali** (variabili d'ambiente davanti al comando, ad esempio `REPS=15 ./misura.sh 32 "base"`)

| Variabile | Default | Significato |
| --- | --- | --- |
| `REPS` | 7 | numero di esecuzioni per ogni misura |
| `C` | 16 | numero di cluster |
| `T` | 40 | iterazioni per gli autovettori |
| `I` | 100 | iterazioni massime del k-means |
| `DS` | dataset 2000×64 della versione | file dataset da usare |
| `OMP_NUM_THREADS` | numero di core | solo per `64omp`: thread di OpenMP |

Con `c` e `T` diversi da 16 e 40, o con un altro dataset, i riferimenti non valgono: lo script lo segnala e salta il controllo (vedi "Problemi frequenti").

## Cosa segnare nella relazione

Ogni misura aggiunge una riga al file `risultati/tempi_<versione>.csv` (si apre con Excel o LibreOffice): quel file è la vostra tabella delle versioni intermedie. Ognuno ha il proprio CSV, quindi non ci sono conflitti su git.

| Colonna del CSV | Cosa contiene |
| --- | --- |
| `dataset` | dimensioni, cluster e T della misura (es. `size-2000x64_c-16_T40`): gli speedup si calcolano solo tra righe con lo stesso valore |
| `ottimizzazione` | l'etichetta che avete scritto |
| `thread` | thread OpenMP usati (`-` se non applicabile) |
| `min_s`, `mediana_s`, `max_s` | tempo EIG, in secondi, sulle esecuzioni |
| `maxdiffY` | massima differenza della matrice Y dal riferimento |
| `speedup_vs_base` | mediana della prima riga diviso mediana di questa riga |
| `speedup_vs_prec` | lo stesso rispetto alla riga precedente |

Per ogni versione, nella relazione conviene riportare:

1. una tabella con una riga per ottimizzazione: nome, tecnica usata (loop vectorization, loop unrolling, cache blocking, OpenMP…), mediana in secondi, speedup rispetto alla base e rispetto alla riga precedente;
2. un grafico a barre delle mediane, nell'ordine in cui le ottimizzazioni sono state introdotte;
3. due righe su *perché* ha funzionato, o non ha funzionato (meno istruzioni di controllo, più parallelismo SIMD, meno cache miss…);
4. la conferma di correttezza, cioè la colonna `maxdiffY`;
5. le condizioni di misura: processore (`lscpu | grep "Model name"`), numero di core, versione di gcc (`gcc --version`), dataset e parametri (2000×64, c = 16, T = 40, I = 100) e il numero di esecuzioni. Le opzioni di compilazione sono quelle di `setup.py` (`-O0`): non cambiatele.

Per sapere *quale fase* ha guadagnato tempo (K-NN, autovettori…) serve la misura per fase, spiegata in "Tempi per fase".

## Sezione 32: float + SSE

Chi segue la versione 32 lavora in `ProgettoGruppoX/src/32/` (`spectral32.c`, `spectral32.nasm`, `common.h`) e misura con `./misura.sh 32 "<etichetta>"`. Usa il dataset `dataset-n2000xD64-c16-32.ds2` (float) e confronta Y con `Y_32_size-2000x64_c-16.ds2` con tolleranza 1e-5; il codice di partenza dista \~5e-7.

**Primo giro**

```bash
./misura.sh 32 "base: knngraph con distrow"
```

**Riga "C puro" (opzionale, ma utile alla relazione).** `spectral32.c` contiene anche `knngraph_c`, la versione di base tutta in C. Per misurarla, in `spectral()` sostituite temporaneamente `knngraph(input);` con `knngraph_c(input);`, lanciate `./misura.sh 32 "knngraph in C puro"` e rimettete `knngraph(input);`. Sul nostro banco di prova la fase K-NN passa da circa 0,53 s a circa 0,04 s con l'assembly: è l'ordine di grandezza da aspettarsi.

**Dove guardare dopo.** Con `distrow` in assembly, nel nostro banco di prova la fase più pesante diventa `eigenvectors` (circa 0,085 s contro 0,045 s del K-NN; l'affinità è trascurabile). Prima di scegliere la prossima ottimizzazione misurate le singole fasi (sezione "Tempi per fase").

**Attenzioni specifiche della 32**

- Anche se la cartella si chiama `32`, il file assembly viene compilato con `nasm -f elf64`: valgono le convenzioni a 64 bit di `C_calling_conventions` (parametri in RDI, RSI, RDX, RCX, R8, R9; liberi RAX, R10, R11 e i registri XMM).
- `movaps` e gli operandi in memoria a 128 bit richiedono indirizzi multipli di 16. `test.py` allinea il dataset a 16 byte, ma le righe iniziano su un multiplo di 16 solo se D è multiplo di 4: altrimenti `movups`, oppure padding.
- Se passate `params*` all'assembly, non cambiate l'ordine dei campi di `common.h`: gli offset sono usati dal codice assembly (i campi nuovi vanno in coda).
- Provate anche un dataset con D non multiplo di 4 (vedi "Problemi frequenti"): quello fornito ha D = 64 e non scopre gli errori sul ciclo resto.

## Sezione 64: double + AVX

Chi segue la versione 64 lavora in `ProgettoGruppoX/src/64/` (`spectral64.c`, `spectral64.nasm`, `common.h`) e misura con `./misura.sh 64 "<etichetta>"`. Usa `dataset-n2000xD64-c16-64.ds2` (double) e confronta Y con `Y_64_size-2000x64_c-16.ds2` con tolleranza 1e-9; il codice di partenza dista \~1e-15.

**Primo giro**

```bash
./misura.sh 64 "base: tutto in C"
```

Sul nostro banco di prova la base impiega circa 0,61 s di tempo EIG: è la riga da cui parte la tabella. Per capire quali fasi pesano, usate la misura per fase.

**Attenzioni specifiche della 64**

- Un registro YMM contiene 4 double (p = 4); un XMM ne contiene 2. Le istruzioni AVX hanno il prefisso `V` e tre operandi (dispensa SSE/AVX, sez. 7).
- Non mescolate istruzioni SSE (senza `V`) e AVX nella stessa funzione: se serve chiamare codice SSE dopo codice AVX, eseguite prima `vzeroupper`.
- `test.py` allinea il dataset a 32 byte: `vmovapd` su una riga è sicuro solo se l'indirizzo è multiplo di 32. Con D non multiplo di 4 usate `vmovupd` o il padding.
- Le istruzioni AVX lavorano su due "lane" da 128 bit: `vhaddpd` e gli shuffle non spostano dati tra le lane. Per la riduzione finale usate `vextractf128` o `vperm2f128` (sez. 7.2-7.9).
- Con FMA (`vfmadd231pd`) e con la riduzione parallela l'ordine delle somme cambia: le ultime cifre di Y possono differire dalla base. La tolleranza 1e-9 lo permette; se `maxdiffY` supera quel valore, cercate un errore.
- Verificate che il processore supporti AVX e FMA: `grep -o -w 'avx\|avx2\|fma' /proc/cpuinfo | sort -u`.

## Sezione 64 omp: OpenMP

Chi segue la versione 64 omp lavora in `ProgettoGruppoX/src/64omp/` e misura con `./misura.sh 64omp "<etichetta>"`. Dataset, riferimenti e tolleranza sono quelli della versione 64; la compilazione usa `-fopenmp`.

**Primo giro.** Il codice di partenza non contiene ancora direttive OpenMP, quindi il tempo è identico a quello della 64 (circa 0,61 s sul nostro banco di prova).

```bash
OMP_NUM_THREADS=1 ./misura.sh 64omp "base"
```

**Misurare la scalabilità.** Dopo ogni ottimizzazione misurate con più thread (`nproc` dice quanti core avete):

```bash
for t in 1 2 4 8; do OMP_NUM_THREADS=$t ./misura.sh 64omp "omp su knngraph"; done
```

Nel CSV la colonna `thread` distingue le righe. In questo caso guardate `speedup_vs_base`, perché `speedup_vs_prec` confronterebbe due conteggi di thread diversi. Per la relazione servono due confronti: lo speedup rispetto alla stessa versione con 1 thread e il tempo rispetto alla versione 64 (`risultati/tempi_64.csv`, misurata sulla stessa macchina).

**Attenzioni specifiche della 64 omp**

- Ripetete il controllo di correttezza con più thread: una *race condition* può dare risultati giusti a volte e sbagliati altre. Rilanciate la misura più volte con 4 o 8 thread.
- Parallelizzate cicli le cui iterazioni sono indipendenti (`#pragma omp parallel for`, "Tecniche HW", sez. 1.4). Le somme su variabili condivise richiedono `reduction` o somme parziali per thread.
- Con 1 thread il programma OpenMP può essere un po' più lento della 64: è il costo della gestione dei thread, e va riportato nella relazione.
- Chiudete gli altri programmi: con più thread la variabilità delle misure cresce. Se `max_s` è molto lontano da `min_s`, ripetete con `REPS=15`.

## Tempi per fase

Il tempo EIG somma quattro fasi: `knngraph`, `affinity`, `eigenvectors` e `normalize`. Per vedere quale migliora con la vostra ottimizzazione, sostituite temporaneamente la funzione `spectral()` nel vostro file C (`spectral32.c`, `spectral64.c` o `spectral64omp.c`, che hanno la stessa struttura) con questa versione:

```c
#include <time.h>
static double tnow(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec*1e-9; }

void spectral(params* input){
	double t0 = tnow();
	knngraph(input);      double t1 = tnow();
	affinity(input);      double t2 = tnow();
	eigenvectors(input);  double t3 = tnow();
	normalize(input);     double t4 = tnow();
	fprintf(stderr, "FASI knn %.4f | affinity %.4f | eigenvectors %.4f | normalize %.4f\n", t1-t0, t2-t1, t3-t2, t4-t3);
}
```

Poi lanciate `./misura.sh <versione> "<etichetta>"` come al solito: a ogni esecuzione compare una riga `FASI ...` nel terminale, con i secondi di ciascuna fase. Annotate le righe tipiche accanto all'etichetta, ad esempio nel messaggio di commit o in un file di appunti.

Quando avete finito, **riportate `spectral()` com'era**: la riga su `stderr` non deve restare nel codice consegnato, e il tempo di una versione che stampa non è confrontabile con le altre.

Sulla versione 32, con la distrow in assembly, il banco di prova mostra circa 0,045 s per `knngraph`, 0,001 s per `affinity`, 0,085 s per `eigenvectors` e meno di 0,001 s per `normalize`.

## Problemi frequenti

| Sintomo | Causa probabile | Cosa fare |
| --- | --- | --- |
| `ERRORE di compilazione` | errore di `nasm` o `gcc` | aprite `risultati/build_<versione>.log` e cercate la prima riga con `error` |
| La compilazione fallisce per un file che non avete toccato | `setup.py` compila insieme le tre versioni: un errore nella cartella di un collega blocca anche voi | lavorate ognuno su un proprio branch o clone e unite le modifiche solo quando compilano |
| `ModuleNotFoundError: gruppoX` | `test.py` lanciato a mano senza il percorso del pacchetto | usate `misura.sh`, oppure `PYTHONPATH=ProgettoGruppoX python3 test.py ...` |
| `Correttezza: ERRORE`, `maxdiffY` grande (\~1) | bug nel calcolo | confrontate con la versione precedente (git) e cercate l'ultima modifica |
| `ERRORE` con `maxdiffY` piccolo ma etichette diverse | caso limite di parità tra distanze | controllate l'ordine di inserimento dei vicini: a parità vince l'indice minore |
| `Segmentation fault` | `movaps`/`vmovapd` su indirizzo non allineato, registri non rispettati o stack disallineato | provate `movups`/`vmovupd`, rileggete le convenzioni di chiamata, provate un dataset con D non multiplo di 4 |
| Tempi molto diversi tra esecuzioni | altri programmi attivi, risparmio energetico | chiudete i programmi, collegate l'alimentazione, usate `REPS=15` |
| Una modifica al `.nasm` sembra non avere effetto | l'estensione non è stata ricollegata | `misura.sh` ricompila sempre con `--force`: se compilate a mano usate `python3 setup.py build_ext --inplace --force` |
| I file di riferimento sono stati sovrascritti | `test.py` lanciato nella cartella radice | `git checkout -- Y_32_size-2000x64_c-16.ds2 Y_64_size-2000x64_c-16.ds2 labels_32_size-2000x64_c-16.ds2 labels_64_size-2000x64_c-16.ds2`, poi cancellate la cartella `riferimenti/` e rilanciate |
| `correttezza NON verificata` | dataset o parametri senza riferimento | vedi qui sotto |

**Provare altre dimensioni (ad esempio D non multiplo di 4).** I riferimenti esistono solo per 2000×64 con c = 16 e T = 40, ma gli errori sul ciclo resto emergono proprio con altre dimensioni. Si usa come riferimento l'output del codice *prima* della modifica:

1. Create un dataset con un piccolo script, ad esempio `mkds.py` nella cartella radice, ed eseguitelo con `python3 mkds.py`:

```python
import numpy as np, struct
from sklearn.datasets import make_blobs
def salva(X, nome):
    with open(nome, 'wb') as f:
        f.write(struct.pack('ii', *X.shape)); X.tofile(f)
X, _ = make_blobs(n_samples=1003, n_features=50, centers=8, random_state=0)
salva(X.astype('float32'), 'altro-32.ds2')
salva(X.astype('float64'), 'altro-64.ds2')
```

2. Tornate al codice precedente alla modifica (`git stash`, oppure un checkout del commit precedente) e lanciate: `DS=$PWD/altro-32.ds2 C=8 ./misura.sh 32 prova`. Lo script avvisa che manca il riferimento e non registra tempi.
3. Copiate l'output come riferimento: `cp risultati/32/Y_32_size-1003x50_c-8.ds2 risultati/32/labels_32_size-1003x50_c-8.ds2 riferimenti/`.
4. Tornate al codice nuovo e ripetete il comando del punto 2: ora il confronto avviene. Per 64 e 64 omp usate `altro-64.ds2` e `Y_64_...`; i tempi di questo dataset finiscono nel CSV con il proprio nome di dataset e non alterano gli speedup della tabella principale.

Se l'ottimizzazione è giusta, `maxdiffY` resta sotto la tolleranza anche su queste dimensioni.

## Appendice: script `misura.sh` e `confronta.py`

Salvate i due file nella cartella radice, accanto a `test.py`, e rendete eseguibile il primo con `chmod +x misura.sh`. Non modificano nulla del progetto: scrivono solo in `riferimenti/` e `risultati/` (conviene aggiungere queste due cartelle a `.gitignore`, tranne i file `risultati/tempi_*.csv`, che vanno condivisi).

**misura.sh**

```bash
#!/bin/bash
# Compila, esegue test.py piu' volte, controlla la correttezza e registra i tempi.
#
# Uso:    ./misura.sh <32|64|64omp> "<etichetta dell'ottimizzazione>"
# Esempi: ./misura.sh 32 "base"
#         ./misura.sh 32 "unrolling x4"
#         OMP_NUM_THREADS=4 ./misura.sh 64omp "omp knngraph"
#
# Parametri opzionali (variabili d'ambiente, tra parentesi il valore di default):
#   REPS (7)   numero di esecuzioni       C (16)  numero di cluster
#   T (40)     iterazioni autovettori     I (100) iterazioni k-means
#   DS         dataset (quello da 2000x64 della versione scelta)
#   REF        cartella dei riferimenti (./riferimenti)
set -o pipefail

VER=${1:?uso: ./misura.sh <32|64|64omp> \"<etichetta>\"}
LABEL=${2:-senza-etichetta}
case "$VER" in 32|64|64omp) ;; *) echo "versione non valida: $VER (usa 32, 64 o 64omp)"; exit 1;; esac

REPS=${REPS:-7}; C=${C:-16}; T=${T:-40}; I=${I:-100}
export T                     # letta da confronta.py
BITS=${VER%omp}
ROOT=$(cd "$(dirname "$0")" && pwd)
DS=${DS:-$ROOT/dataset-n2000xD64-c16-$BITS.ds2}
REF=${REF:-$ROOT/riferimenti}
OUT=$ROOT/risultati/$VER
mkdir -p "$ROOT/risultati" "$OUT"

# 0. Copia dei riferimenti (solo la prima volta)
if [ ! -d "$REF" ]; then
  mkdir -p "$REF" && cp "$ROOT"/Y_*.ds2 "$ROOT"/labels_*.ds2 "$REF"/ \
    && echo "[0/3] riferimenti copiati in $REF"
fi

# 1. Compilazione (--force: ricompila e ricollega sempre, anche se cambia solo un .nasm)
echo "[1/3] compilazione..."
( cd "$ROOT/ProgettoGruppoX" && python3 setup.py build_ext --inplace --force ) \
    > "$ROOT/risultati/build_$VER.log" 2>&1 \
  || { echo "ERRORE di compilazione, vedi risultati/build_$VER.log"; exit 1; }

# 2. Esecuzioni (in risultati/<versione>/, cosi' i riferimenti non vengono toccati)
echo "[2/3] esecuzione ($REPS volte, c=$C T=$T I=$I)..."
cd "$OUT" && rm -f Y_*.ds2 labels_*.ds2 tempi.txt
for r in $(seq "$REPS"); do
  PYTHONPATH="$ROOT/ProgettoGruppoX" python3 "$ROOT/test.py" "$DS" "$C" "$T" "$I" "$VER" -s \
      | tr '\n' ' ' >> tempi.txt || { echo "ERRORE: test.py e' fallito"; exit 1; }
  echo >> tempi.txt
done

# 3. Correttezza + statistiche + riga nel file CSV
echo "[3/3] confronto con i riferimenti"
python3 "$ROOT/confronta.py" "$VER" "$REF" "$OUT/tempi.txt" "$LABEL" "$ROOT/risultati/tempi_$VER.csv"
```

**confronta.py**

```python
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
```
