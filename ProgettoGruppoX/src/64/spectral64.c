#include <stdlib.h>
#include <stdio.h>
#include <immintrin.h>
#include <math.h>
#include <omp.h>
#include "common.h"
#include <time.h>

// Funzioni scritte in assembly (spectral64.nasm)
//   out[j] = distanza^2 tra il punto pi e il punto j del dataset, j = 0..N-1
extern void distrow(const type* DS, const type* pi, int N, int D, type* out);
extern void spmm_row(type* z, const type* U, const int* cols, const type* vals, int ne, int c);
extern void blend(type* Z, const type* U, int n);
extern type dotprod(const type* x, const type* y, int n);
extern void axpy_sub(type* y, const type* x, type r, int n);
extern void scale_div(type* x, type s, int n);
extern void transpose_m(type* dst, const type* src, int r, int k);

/*
*	knngraph_c
*	==========
*
*	Versione di BASE, tutta in C: e' il punto di partenza per il confronto
*	delle prestazioni nella relazione. Non e' usata da spectral().
*
*	Per ogni punto del dataset calcola i K vicini e le relative
*	distanze al quadrato, memorizzandoli in input->nn_id e input->nn_dist.
*	Le liste sono ordinate per distanza; a parita' vince l'indice minore.
*/
void knngraph_c(params* input){
	const int N = input->N;
	const int D = input->D;
	const MATRIX DS = input->DS;

	input->nn_id   = (int*)  _mm_malloc((size_t)N * K * sizeof(int),  align);
	input->nn_dist = (MATRIX)_mm_malloc((size_t)N * K * sizeof(type), align);

	for(int i = 0; i < N; i++){
		int*  id   = &input->nn_id[i*K];		// lista dei vicini di i
		type* dist = &input->nn_dist[i*K];		// e relative distanze^2

		// Lista vuota: K elementi a distanza +infinito (id = -1)
		for(int k = 0; k < K; k++){
			id[k]   = -1;
			dist[k] = INFINITY;
		}

		for(int j = 0; j < N; j++){
			if(j == i) continue;				// un punto non e' vicino di se' stesso

			// distanza euclidea al quadrato tra i e j (il confronto non richiede la radice)
			type d2 = 0;
			for(int t = 0; t < D; t++){
				type diff = DS[i*D + t] - DS[j*D + t];
				d2 += diff * diff;
			}

			// d2 deve battere il piu' lontano dei K attuali (l'ultimo, lista ordinata).
			// Confronto STRETTO: a parita' resta il punto con indice minore,
			// perche' j cresce e quindi i vicini gia' inseriti hanno indice minore.
			if(d2 < dist[K-1]){
				// inserimento ordinato: sposta a destra gli elementi piu' lontani
				// (anche qui confronto stretto, cosi' i pari merito restano prima)
				int p = K - 1;
				while(p > 0 && dist[p-1] > d2){
					dist[p] = dist[p-1];
					id[p]   = id[p-1];
					p--;
				}
				dist[p] = d2;
				id[p]   = j;
			}
		}
	}
}

/*
*	knngraph
*	========
*
*	Stessa funzione di knngraph_c, ma le distanze sono calcolate dalla routine
*	assembly distrow (AVX, 4 double per volta): per ogni punto i, distrow riempie
*	buf[j] con la distanza^2 tra i e j per tutti i j; poi la selezione dei K
*	vicini (identica alla versione C) scorre buf.
*/
void knngraph(params* input){
	const int N = input->N;
	const int D = input->D;
	const MATRIX DS = input->DS;

	input->nn_id   = (int*)  _mm_malloc((size_t)N * K * sizeof(int),  align);
	input->nn_dist = (MATRIX)_mm_malloc((size_t)N * K * sizeof(type), align);
	type* buf = (type*)_mm_malloc((size_t)N * sizeof(type), align);

	for(int i = 0; i < N; i++){
		int*  id   = &input->nn_id[i*K];
		type* dist = &input->nn_dist[i*K];

		for(int k = 0; k < K; k++){
			id[k]   = -1;
			dist[k] = INFINITY;
		}

		distrow(DS, &DS[i*D], N, D, buf);			// distanze di i da tutti i punti

		for(int j = 0; j < N; j++){
			if(j == i) continue;
			type d2 = buf[j];
			if(d2 < dist[K-1]){
				int p = K - 1;
				while(p > 0 && dist[p-1] > d2){
					dist[p] = dist[p-1];
					id[p]   = id[p-1];
					p--;
				}
				dist[p] = d2;
				id[p]   = j;
			}
		}
	}
	_mm_free(buf);
}

/*
*	affinity
*	========
*
*	A partire dalle liste dei K vicini costruisce il grafo simmetrico,
*	le scale locali, la matrice di affinita' W, i gradi e la matrice
*	normalizzata M, memorizzata in forma sparsa (input->row_ptr,
*	input->col_idx, input->val, input->nnz).
*/
// vero se il punto 'cand' compare tra i K vicini del punto 'p'
static inline int is_neighbor(const int* nn_id, int p, int cand){
	for(int k = 0; k < K; k++)
		if(nn_id[p*K + k] == cand) return 1;
	return 0;
}

void affinity(params* input){
	const int N = input->N;
	const int*  nn_id   = input->nn_id;
	const type* nn_dist = input->nn_dist;

	// ---- Eq. (3): scala locale sigma_i = distanza dall'ottavo vicino ----
	// nn_dist e' al quadrato, quindi sigma_i = sqrt(delta_max)
	type* sigma = (type*)_mm_malloc((size_t)N * sizeof(type), align);
	for(int i = 0; i < N; i++)
		sigma[i] = sqrt(nn_dist[i*K + K-1]);

	// ---- Eq. (2): insieme degli archi E, e dimensione di ogni riga ----
	// (i,j) e' un arco se j e' vicino di i  OPPURE  i e' vicino di j.
	// Ogni riga i riceve: i suoi K vicini ("archi in uscita") piu' i punti k
	// che hanno i tra i propri vicini ma non sono vicini di i ("archi in entrata").
	// Conto prima quanti elementi avra' ogni riga, per allocare CSR esatta.
	input->row_ptr = (int*)_mm_malloc((size_t)(N+1) * sizeof(int), align);
	int* row_ptr = input->row_ptr;
	for(int i = 0; i <= N; i++) row_ptr[i] = 0;

	for(int i = 0; i < N; i++){
		for(int k = 0; k < K; k++){
			int j = nn_id[i*K + k];
			row_ptr[i+1]++;							// arco i -> j, riga i
			if(!is_neighbor(nn_id, j, i))			// i non e' vicino di j:
				row_ptr[j+1]++;						// serve anche j -> i, riga j
		}
	}
	for(int i = 0; i < N; i++)						// somma prefissa: row_ptr[i] = inizio riga i
		row_ptr[i+1] += row_ptr[i];
	input->nnz = row_ptr[N];

	input->col_idx = (int*)  _mm_malloc((size_t)input->nnz * sizeof(int),  align);
	input->val     = (MATRIX)_mm_malloc((size_t)input->nnz * sizeof(type), align);
	int*  col_idx = input->col_idx;
	type* val     = input->val;

	// ---- Eq. (4): pesi W_ij = s_i s_j / (s_i s_j + d^2(i,j)) ----
	// pos[i] = prossima posizione libera nella riga i
	int* pos = (int*)_mm_malloc((size_t)N * sizeof(int), align);
	for(int i = 0; i < N; i++) pos[i] = row_ptr[i];

	for(int i = 0; i < N; i++){
		for(int k = 0; k < K; k++){
			int  j  = nn_id[i*K + k];
			type d2 = nn_dist[i*K + k];				// d^2(i,j), gia' calcolata da knngraph
			type ss = sigma[i] * sigma[j];
			type w  = ss / (ss + d2);

			col_idx[pos[i]] = j;  val[pos[i]++] = w;			// W_ij
			if(!is_neighbor(nn_id, j, i)){
				col_idx[pos[j]] = i;  val[pos[j]++] = w;		// W_ji = W_ij (simmetrica)
			}
		}
	}
	_mm_free(pos);
	_mm_free(sigma);

	// Ordino le colonne di ogni riga (ordinamento per inserimento, le righe sono corte):
	// l'ordine di sommatoria diventa canonico e non dipende dalla costruzione.
	for(int i = 0; i < N; i++){
		for(int a = row_ptr[i] + 1; a < row_ptr[i+1]; a++){
			int  cj = col_idx[a];
			type cv = val[a];
			int  b  = a - 1;
			while(b >= row_ptr[i] && col_idx[b] > cj){
				col_idx[b+1] = col_idx[b];
				val[b+1]     = val[b];
				b--;
			}
			col_idx[b+1] = cj;
			val[b+1]     = cv;
		}
	}

	// ---- Eq. (5): grado g_i = somma dei pesi della riga i ----
	// ---- Eq. (6): M_ij = W_ij / sqrt(g_i g_j) ----
	type* inv_sqrt_g = (type*)_mm_malloc((size_t)N * sizeof(type), align);
	for(int i = 0; i < N; i++){
		type g = 0;
		for(int e = row_ptr[i]; e < row_ptr[i+1]; e++)
			g += val[e];
		inv_sqrt_g[i] = 1.0 / sqrt(g);
	}
	for(int i = 0; i < N; i++)
		for(int e = row_ptr[i]; e < row_ptr[i+1]; e++)
			val[e] = val[e] * inv_sqrt_g[i] * inv_sqrt_g[col_idx[e]];

	_mm_free(inv_sqrt_g);
}

/*
*	eigenvectors
*	============
*
*	Calcola i c autovettori dominanti di M mediante iterazione
*	ortogonale (input->eig_iters iterazioni) e li memorizza in input->U
*	(N x c, row-major, gia' allocata dal chiamante).
*/
// Ortonormalizza le colonne di Z (N x c, row-major) con Gram-Schmidt,
// esattamente come la funzione orthonormalize della traccia:
// ogni colonna j perde la componente lungo le colonne l < j gia' ortonormali,
// poi viene divisa per la propria norma.
//
// Le colonne di Z sono distanti c elementi in memoria: lavorarci direttamente
// significa accessi con passo c. Si trasferisce quindi Z in Zt (c x N), dove
// ogni colonna di Z diventa una riga CONTIGUA, si ortonormalizzano le righe di
// Zt con le routine assembly (prodotto scalare, axpy, divisione per la norma)
// e si ritrasferisce il risultato in Z.
// Zt e' un buffer di lavoro di N x c elementi allocato dal chiamante.
static void orthonormalize(type* Z, int N, int c, type* Zt){
	transpose_m(Zt, Z, N, c);							// Zt = Z^T
	for(int j = 0; j < c; j++){
		type* zj = &Zt[j*N];
		for(int l = 0; l < j; l++){
			const type* zl = &Zt[l*N];
			type r = dotprod(zl, zj, N);				// r = z_l . z_j
			axpy_sub(zj, zl, r, N);						// z_j = z_j - r * z_l
		}
		type nrm = sqrt(dotprod(zj, zj, N));			// z_j = z_j / sqrt(z_j . z_j)
		scale_div(zj, nrm, N);
	}
	transpose_m(Z, Zt, c, N);							// Z = Zt^T
}

void eigenvectors(params* input){
	const int N = input->N;
	const int c = input->c;
	const int T = input->eig_iters;
	const int*  row_ptr = input->row_ptr;
	const int*  col_idx = input->col_idx;
	const type* val     = input->val;

	type* U = (type*)_mm_malloc((size_t)N * c * sizeof(type), align);
	type* Z = (type*)_mm_malloc((size_t)N * c * sizeof(type), align);
	type* Zt = (type*)_mm_malloc((size_t)N * c * sizeof(type), align);	// buffer di lavoro per orthonormalize

	// Eq. (8): U(0)_ij = 1 se i mod c == j, 0 altrimenti; poi ortonormalizzata
	for(int i = 0; i < N*c; i++) U[i] = 0;
	for(int i = 0; i < N; i++) U[i*c + (i % c)] = 1;
	orthonormalize(U, N, c, Zt);

	for(int t = 1; t <= T; t++){
		// Eq. (7): Z = 1/2 (U + M U), con M sparsa in formato CSR
		// (spmm_row: riga i di M U; blend: Z = 0.5 * (U + Z) su tutta la matrice)
		for(int i = 0; i < N; i++)
			spmm_row(&Z[i*c], U, &col_idx[row_ptr[i]], &val[row_ptr[i]], row_ptr[i+1] - row_ptr[i], c);
		blend(Z, U, N*c);
		orthonormalize(Z, N, c, Zt);
		type* tmp = U;  U = Z;  Z = tmp;						// il risultato diventa il nuovo U
	}

	_mm_free(Z);
	_mm_free(Zt);
	input->U = U;
}

/*
*	normalize
*	=========
*
*	Normalizza ogni riga di input->U in modo che abbia norma unitaria,
*	ottenendo (in place) la matrice Y. Una riga nulla resta nulla.
*/
void normalize(params* input){
	const int N = input->N;
	const int c = input->c;
	const type* U = input->U;
	type* Y = input->Y;

	for(int i = 0; i < N; i++){
		type nrm = 0;
		for(int j = 0; j < c; j++)
			nrm += U[i*c + j] * U[i*c + j];
		nrm = sqrt(nrm);
		// Eq. (9): y_i = u_i / ||u_i||; una riga nulla resta nulla
		for(int j = 0; j < c; j++)
			Y[i*c + j] = (nrm > 0) ? U[i*c + j] / nrm : 0;
	}
}

/*
*	spectral
*	========
*
*	Calcola la matrice Y, ossia la matrice U dei c autovettori dominanti
*	della matrice di affinita' normalizzata del grafo dei K vicini,
*	con le righe normalizzate a norma unitaria.
*	Il clustering delle righe di Y (k-means) e' eseguito in Python.
*
*	input->U deve essere allocata dal chiamante (N x c elementi);
*	al termine contiene Y.
*	Le strutture intermedie allocate qui vanno liberate con spectral_free.
*/
static double tnow(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec*1e-9; }

void spectral(params* input){
	double t0 = tnow();
	knngraph(input);      double t1 = tnow();
	affinity(input);      double t2 = tnow();
	eigenvectors(input);  double t3 = tnow();
	normalize(input);     double t4 = tnow();
	fprintf(stderr, "FASI knn %.4f | affinity %.4f | eigenvectors %.4f | normalize %.4f\n", t1-t0, t2-t1, t3-t2, t4-t3);
}

/*
*	spectral_free
*	=============
*
*	Libera eventuali strutture intermedie
*/
void spectral_free(params* input){
	if(input->nn_id)   { _mm_free(input->nn_id);   input->nn_id   = NULL; }
	if(input->nn_dist) { _mm_free(input->nn_dist); input->nn_dist = NULL; }
	if(input->row_ptr) { _mm_free(input->row_ptr); input->row_ptr = NULL; }
	if(input->col_idx) { _mm_free(input->col_idx); input->col_idx = NULL; }
	if(input->val)     { _mm_free(input->val);     input->val     = NULL; }
	if(input->U)       { _mm_free(input->U);       input->U       = NULL; }
}
