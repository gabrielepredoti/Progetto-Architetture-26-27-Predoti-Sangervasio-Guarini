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