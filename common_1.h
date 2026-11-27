#ifndef SPECTRAL_COMMON
#define SPECTRAL_COMMON

#define	type	double
#define	align	32

#define	MATRIX		type*
#define	VECTOR		type*

// Numero di vicini del grafo K-NN: costante del problema
#define	K	8

typedef struct{
	// ---------------- Ingresso ----------------
	MATRIX DS;					// dataset (N x D)
	// ---------------- Uscita ----------------
	MATRIX Y;					// i c autovettori dominanti (N x c, row-major);
								// al termine le righe sono normalizzate (matrice Y)
	// ---------------- Parametri e dimensioni ----------------
	int N;						// numero di righe del dataset
	int D;						// numero di colonne/feature del dataset
	int c;						// numero di cluster (= numero di autovettori)
	int eig_iters;				// numero di iterazioni T per il calcolo degli autovettori
	int silent;					// modalita' silenziosa
	// ---------------- Strutture intermedie ----------------
	// NB: aggiunte IN CODA, cosi' gli offset dei campi sopra (usati
	// dal codice assembly) restano invariati.
	int* nn_id;					// K vicini di ogni punto (N x K, row-major), ordinati per distanza
	MATRIX nn_dist;				// distanze AL QUADRATO dei K vicini (N x K), stesso ordine di nn_id
	int* row_ptr;				// matrice M in formato CSR: puntatori di riga (N+1 elementi)
	int* col_idx;				// CSR: indici di colonna (nnz elementi)
	MATRIX val;					// CSR: valori (nnz elementi)
	int nnz;					// numero di elementi non nulli di M
	MATRIX U;					// i c autovettori dominanti prima della normalizzazione (N x c, row-major)
} params;

#endif
