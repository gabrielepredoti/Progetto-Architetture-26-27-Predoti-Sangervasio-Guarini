%include "sseutils64.nasm"

default rel

section .data			; Sezione contenente dati inizializzati
	align 8
mezzo		dq	0.5			; costante 0.5 (usata da blend)
section .bss			; Sezione contenente dati non inizializzati

section .text			; Sezione contenente il codice macchina

; ------------------------------------------------------------
; Funzioni
; ------------------------------------------------------------

global distrow
global spmm_row
global blend
global dotprod
global axpy_sub
global scale_div
global transpose_m
; ------------------------------------------------------------
; distrow
; -------
; Calcola le distanze euclidee AL QUADRATO tra un punto e tutti i
; punti del dataset:
;
;     out[j] = sum_{t=0..D-1} (pi[t] - DS[j*D + t])^2     j = 0..N-1
;
; Prototipo C:
;     void distrow(const double* DS, const double* pi, int N, int D, double* out);
;
; Parametri (convenzione C a 64 bit, cfr. C_calling_conventions, sez. 2:
; i primi parametri interi/puntatori sono passati nei registri
; RDI, RSI, RDX, RCX, R8, R9, nell'ordine in cui compaiono):
;     RDI = DS   (N x D double, row-major)
;     RSI = pi   (punto di riferimento, D double)
;     EDX = N
;     ECX = D
;     R8  = out  (N double)
;
; Tecniche (Tecniche HW, sez. 1.1 e 1.2; dispensa SSE/AVX, sez. 7-8).
; Con i double un registro YMM contiene p = 4 elementi. Per ogni riga:
;   1. loop vectorization + loop unrolling con UNROLL = 4: ogni iterazione
;      del ciclo srotolato elabora p*UNROLL = 16 coordinate, con 4 accumulatori
;      packed indipendenti (YMM0, YMM3, YMM4, YMM5). Le 4 catene di somme non
;      dipendono l'una dall'altra, quindi le unita' SIMD replicate possono
;      lavorare in parallelo (ILP) e le istruzioni di controllo del ciclo
;      (cmp, dec, jmp, add dei puntatori) vengono eseguite 1 volta ogni 16
;      coordinate invece che ogni 4;
;   2. ciclo quoziente: (D mod 16) / 4 iterazioni da 4 coordinate, con
;      l'accumulatore YMM0 (le coordinate che non bastano per un blocco da 16);
;   3. riduzione: i 4 accumulatori si sommano a coppie (VADDPD), poi
;      VEXTRACTF128 + VADDPD portano la meta' alta di YMM0 su quella bassa
;      e VHADDPD somma i due double rimasti;
;   4. ciclo resto: le D mod 4 coordinate rimaste, una alla volta (SD).
; Le righe non sono necessariamente allineate a 32 byte (lo sono solo se
; D e' multiplo di 4), quindi si usa VMOVUPD al posto di VMOVAPD.
;
; Il puntatore al dataset (RDI) viene fatto avanzare insieme alla scansione:
; dopo D elementi punta gia' all'inizio della riga successiva.
;
; Nota: le somme parziali sono 16 invece di 4, quindi l'ordine delle addizioni
; cambia rispetto alla versione C. L'addizione floating-point non e'
; associativa (Tecniche HW, sez. 2.1): il risultato puo' differire
; dall'ultima cifra, ma l'errore resta dell'ordine di 1e-15 (double).
;
; VZEROUPPER prima di RET: la funzione ha usato i registri YMM e il codice C
; chiamante puo' usare istruzioni SSE (dispensa SSE/AVX, sez. 8).
;
; Registri usati: RAX, RCX, RDX, RSI, RDI, R8, R9, R10, R11 e i registri YMM,
; tutti modificabili dalla funzione chiamata senza doverli ripristinare
; (cfr. C_calling_conventions, sez. 2): nessun registro da salvare.
; ------------------------------------------------------------
distrow:
		mov		r9d, ecx
		shr		r9d, 4				; R9D  = D / 16        (iterazioni del ciclo srotolato)
		mov		r11d, ecx
		and		r11d, 15
		shr		r11d, 2				; R11D = (D mod 16) / 4 (iterazioni del ciclo quoziente)
		and		ecx, 3				; ECX  = D mod 4        (iterazioni del ciclo resto)

.riga:							; per ogni punto j del dataset
		cmp		edx, 0				; EDX = punti ancora da elaborare
		jle		.fine
		vxorpd		ymm0, ymm0, ymm0	; 4 accumulatori packed = 0
		vxorpd		ymm3, ymm3, ymm3
		vxorpd		ymm4, ymm4, ymm4
		vxorpd		ymm5, ymm5, ymm5
		mov		rax, rsi			; RAX = puntatore alla coordinata corrente di pi
		mov		r10d, r9d			; R10D = contatore del ciclo srotolato

.srotolato:						; 16 coordinate per iterazione
		cmp		r10d, 0
		je		.quoziente_inizio
		vmovupd		ymm1, [rax]		; pi[t..t+3]
		vmovupd		ymm2, [rdi]		; DS[j*D + t .. t+3]
		vsubpd		ymm1, ymm1, ymm2
		vmulpd		ymm1, ymm1, ymm1
		vaddpd		ymm0, ymm0, ymm1
		vmovupd		ymm6, [rax+32]		; pi[t+4..t+7]
		vmovupd		ymm7, [rdi+32]
		vsubpd		ymm6, ymm6, ymm7
		vmulpd		ymm6, ymm6, ymm6
		vaddpd		ymm3, ymm3, ymm6
		vmovupd		ymm8, [rax+64]		; pi[t+8..t+11]
		vmovupd		ymm9, [rdi+64]
		vsubpd		ymm8, ymm8, ymm9
		vmulpd		ymm8, ymm8, ymm8
		vaddpd		ymm4, ymm4, ymm8
		vmovupd		ymm10, [rax+96]		; pi[t+12..t+15]
		vmovupd		ymm11, [rdi+96]
		vsubpd		ymm10, ymm10, ymm11
		vmulpd		ymm10, ymm10, ymm10
		vaddpd		ymm5, ymm5, ymm10
		add		rax, 128
		add		rdi, 128
		dec		r10d
		jmp		.srotolato

.quoziente_inizio:
		mov		r10d, r11d			; R10D = contatore del ciclo quoziente

.quoziente:						; 4 coordinate per iterazione (al piu' 3 volte)
		cmp		r10d, 0
		je		.riduzione
		vmovupd		ymm1, [rax]
		vmovupd		ymm2, [rdi]
		vsubpd		ymm1, ymm1, ymm2
		vmulpd		ymm1, ymm1, ymm1
		vaddpd		ymm0, ymm0, ymm1
		add		rax, 32
		add		rdi, 32
		dec		r10d
		jmp		.quoziente

.riduzione:						; somma dei 4 accumulatori e somma orizzontale
		vaddpd		ymm0, ymm0, ymm3	; YMM0 = acc0 + acc1
		vaddpd		ymm4, ymm4, ymm5	; YMM4 = acc2 + acc3
		vaddpd		ymm0, ymm0, ymm4	; YMM0 = somma dei 4 accumulatori
		vextractf128	xmm1, ymm0, 1		; XMM1 = double 2,3 di YMM0
		vaddpd		xmm0, xmm0, xmm1	; XMM0 = (s0+s2, s1+s3)
		vhaddpd		xmm0, xmm0, xmm0	; XMM0[0] = s0+s1+s2+s3
		mov		r10d, ecx			; R10D = contatore del ciclo resto

.resto:							; una coordinata per iterazione
		cmp		r10d, 0
		je		.scrivi
		vmovsd		xmm1, [rax]
		vmovsd		xmm2, [rdi]
		vsubsd		xmm1, xmm1, xmm2
		vmulsd		xmm1, xmm1, xmm1
		vaddsd		xmm0, xmm0, xmm1
		add		rax, 8
		add		rdi, 8
		dec		r10d
		jmp		.resto

.scrivi:
		vmovsd		[r8], xmm0			; out[j]
		add		r8, 8
		dec		edx
		jmp		.riga

.fine:
		vzeroupper
		ret

; ------------------------------------------------------------
; spmm_row
; --------
; Calcola UNA riga del prodotto sparso M * U (M in formato CSR):
;
;     z[j] = sum_{e=0..ne-1} vals[e] * U[cols[e]*c + j]          j = 0..c-1
;
; cioe' la combinazione lineare delle righe di U indicate da cols[],
; con pesi vals[]. Con ne = 0 scrive tutti zeri.
;
; Prototipo C:
;     void spmm_row(double* z, const double* U, const int* cols,
;                   const double* vals, int ne, int c);
;
; Parametri (convenzione C a 64 bit, sez. 2: primi sei parametri interi/puntatori
; in RDI, RSI, RDX, RCX, R8, R9):
;     RDI = z      (c double, risultato)
;     RSI = U      (N x c double, row-major)
;     RDX = cols   (ne int: indici di colonna degli elementi non nulli della riga)
;     RCX = vals   (ne double: valori degli elementi non nulli della riga)
;     R8D = ne
;     R9D = c
;
; Tecniche: loop vectorization (p = 4 double per YMM) e loop unrolling.
; Le colonne j di z vengono prodotte a blocchi, tenendo i risultati parziali
; IN REGISTRO per tutto il ciclo sugli elementi non nulli (nessun accesso
; in memoria a z finche' il blocco non e' finito):
;   - blocchi da 16 colonne: 4 accumulatori YMM indipendenti (UNROLL = 4);
;   - poi blocchi da 4 colonne: 1 accumulatore;
;   - infine le colonne rimaste (c mod 4), una alla volta (SD).
; Per ogni elemento non nullo, il peso vals[e] viene replicato in tutte le
; posizioni di un registro con VBROADCASTSD e moltiplicato per la parte di
; riga di U; si usano VMULPD + VADDPD separati (no FMA), nello stesso ordine
; delle somme della versione C: il risultato e' IDENTICO bit a bit.
;
; Registri usati: RAX, RCX, RDX, RSI, RDI, R8, R9, R10, R11 e i registri YMM
; (tutti modificabili senza ripristino, sez. 2): nessun registro da salvare.
; ------------------------------------------------------------
spmm_row:
		mov		r11d, 0				; R11 = scostamento in byte della colonna j corrente (j*8)

.blocco16:						; blocchi da 16 colonne
		mov		eax, r11d
		shr		eax, 3				; EAX = j
		add		eax, 16
		cmp		eax, r9d			; j + 16 > c ?
		jg		.blocco4
		vxorpd		ymm0, ymm0, ymm0	; 4 accumulatori = 0
		vxorpd		ymm1, ymm1, ymm1
		vxorpd		ymm2, ymm2, ymm2
		vxorpd		ymm3, ymm3, ymm3
		mov		r10d, 0				; R10D = e (indice dell'elemento non nullo)
.e16:
		cmp		r10d, r8d
		jge		.salva16
		mov		eax, [rdx+r10*4]		; EAX = cols[e]
		imul		eax, r9d			; EAX = cols[e] * c
		shl		rax, 3				; in byte
		add		rax, rsi
		add		rax, r11			; RAX = &U[cols[e]*c + j]
		vbroadcastsd	ymm4, [rcx+r10*8]	; YMM4 = vals[e] in tutte le posizioni
		vmovupd		ymm5, [rax]
		vmulpd		ymm5, ymm5, ymm4
		vaddpd		ymm0, ymm0, ymm5
		vmovupd		ymm6, [rax+32]
		vmulpd		ymm6, ymm6, ymm4
		vaddpd		ymm1, ymm1, ymm6
		vmovupd		ymm7, [rax+64]
		vmulpd		ymm7, ymm7, ymm4
		vaddpd		ymm2, ymm2, ymm7
		vmovupd		ymm8, [rax+96]
		vmulpd		ymm8, ymm8, ymm4
		vaddpd		ymm3, ymm3, ymm8
		inc		r10d
		jmp		.e16
.salva16:
		vmovupd		[rdi+r11], ymm0
		vmovupd		[rdi+r11+32], ymm1
		vmovupd		[rdi+r11+64], ymm2
		vmovupd		[rdi+r11+96], ymm3
		add		r11, 128
		jmp		.blocco16

.blocco4:						; blocchi da 4 colonne
		mov		eax, r11d
		shr		eax, 3
		add		eax, 4
		cmp		eax, r9d			; j + 4 > c ?
		jg		.blocco1
		vxorpd		ymm0, ymm0, ymm0
		mov		r10d, 0
.e4:
		cmp		r10d, r8d
		jge		.salva4
		mov		eax, [rdx+r10*4]
		imul		eax, r9d
		shl		rax, 3
		add		rax, rsi
		add		rax, r11
		vbroadcastsd	ymm4, [rcx+r10*8]
		vmovupd		ymm5, [rax]
		vmulpd		ymm5, ymm5, ymm4
		vaddpd		ymm0, ymm0, ymm5
		inc		r10d
		jmp		.e4
.salva4:
		vmovupd		[rdi+r11], ymm0
		add		r11, 32
		jmp		.blocco4

.blocco1:						; colonne rimaste, una per volta
		mov		eax, r11d
		shr		eax, 3
		cmp		eax, r9d			; j >= c ?
		jge		.fine
		vxorpd		xmm0, xmm0, xmm0
		mov		r10d, 0
.e1:
		cmp		r10d, r8d
		jge		.salva1
		mov		eax, [rdx+r10*4]
		imul		eax, r9d
		shl		rax, 3
		add		rax, rsi
		add		rax, r11
		vmovsd		xmm4, [rcx+r10*8]
		vmovsd		xmm5, [rax]
		vmulsd		xmm5, xmm5, xmm4
		vaddsd		xmm0, xmm0, xmm5
		inc		r10d
		jmp		.e1
.salva1:
		vmovsd		[rdi+r11], xmm0
		add		r11, 8
		jmp		.blocco1

.fine:
		vzeroupper
		ret

; ------------------------------------------------------------
; blend
; -----
; Passo finale dell'Eq. (7), Z = 1/2 (U + M U), su n elementi consecutivi:
; dopo spmm_row Z contiene M U, quindi
;
;     Z[k] = 0.5 * (U[k] + Z[k])          k = 0..n-1
;
; Prototipo C:
;     void blend(double* Z, const double* U, int n);
;
; Parametri:  RDI = Z (n double, in/out),  RSI = U (n double),  EDX = n
;
; Tecnica: loop vectorization (ciclo quoziente a 4 double + ciclo resto scalare).
;
; Registri usati: RCX, RDX, RSI, RDI e i registri YMM (modificabili senza ripristino).
; ------------------------------------------------------------
blend:
		vbroadcastsd	ymm4, [mezzo]		; YMM4 = (0.5, 0.5, 0.5, 0.5)
		mov		ecx, edx
		shr		ecx, 2				; ECX = n / 4
		and		edx, 3				; EDX = n mod 4

.quoziente:
		cmp		ecx, 0
		je		.resto
		vmovupd		ymm0, [rsi]
		vmovupd		ymm1, [rdi]
		vaddpd		ymm0, ymm0, ymm1	; U + Z
		vmulpd		ymm0, ymm0, ymm4	; 0.5 * (U + Z)
		vmovupd		[rdi], ymm0
		add		rsi, 32
		add		rdi, 32
		dec		ecx
		jmp		.quoziente

.resto:
		cmp		edx, 0
		je		.fine
		vmovsd		xmm0, [rsi]
		vmovsd		xmm1, [rdi]
		vaddsd		xmm0, xmm0, xmm1
		vmulsd		xmm0, xmm0, xmm4
		vmovsd		[rdi], xmm0
		add		rsi, 8
		add		rdi, 8
		dec		edx
		jmp		.resto

.fine:
		vzeroupper
		ret

; ------------------------------------------------------------
; dotprod
; -------
; Prodotto scalare di due vettori di n double:
;
;     return sum_{i=0..n-1} x[i] * y[i]
;
; Prototipo C:
;     double dotprod(const double* x, const double* y, int n);
;
; Parametri:  RDI = x,  RSI = y,  EDX = n
; Valore di ritorno: XMM0 (i valori floating-point si restituiscono in XMM0, sez. 2)
;
; Tecniche (come distrow): loop vectorization + loop unrolling con UNROLL = 4.
;   - ciclo srotolato: 16 elementi per iterazione, 4 accumulatori YMM
;     indipendenti (YMM0..YMM3);
;   - ciclo quoziente: 4 elementi per iterazione, accumulatore YMM0;
;   - riduzione: somma dei 4 accumulatori, poi VEXTRACTF128 + VADDPD + VHADDPD;
;   - ciclo resto: gli ultimi n mod 4 elementi, uno alla volta.
; Le somme vengono fatte in un ordine diverso dal C (addizione floating-point
; non associativa): il risultato puo' differire nell'ultima cifra.
;
; Registri usati: RCX, RDX, RSI, RDI e i registri YMM (modificabili senza ripristino).
; ------------------------------------------------------------
dotprod:
		mov		ecx, edx
		shr		ecx, 4				; ECX = n / 16
		and		edx, 15				; EDX = n mod 16
		vxorpd		ymm0, ymm0, ymm0
		vxorpd		ymm1, ymm1, ymm1
		vxorpd		ymm2, ymm2, ymm2
		vxorpd		ymm3, ymm3, ymm3

.srotolato:						; 16 elementi per iterazione
		cmp		ecx, 0
		je		.quoziente_inizio
		vmovupd		ymm4, [rdi]
		vmovupd		ymm5, [rsi]
		vmulpd		ymm4, ymm4, ymm5
		vaddpd		ymm0, ymm0, ymm4
		vmovupd		ymm6, [rdi+32]
		vmovupd		ymm7, [rsi+32]
		vmulpd		ymm6, ymm6, ymm7
		vaddpd		ymm1, ymm1, ymm6
		vmovupd		ymm8, [rdi+64]
		vmovupd		ymm9, [rsi+64]
		vmulpd		ymm8, ymm8, ymm9
		vaddpd		ymm2, ymm2, ymm8
		vmovupd		ymm10, [rdi+96]
		vmovupd		ymm11, [rsi+96]
		vmulpd		ymm10, ymm10, ymm11
		vaddpd		ymm3, ymm3, ymm10
		add		rdi, 128
		add		rsi, 128
		dec		ecx
		jmp		.srotolato

.quoziente_inizio:
		mov		ecx, edx
		shr		ecx, 2				; ECX = (n mod 16) / 4
		and		edx, 3				; EDX = n mod 4

.quoziente:						; 4 elementi per iterazione
		cmp		ecx, 0
		je		.riduzione
		vmovupd		ymm4, [rdi]
		vmovupd		ymm5, [rsi]
		vmulpd		ymm4, ymm4, ymm5
		vaddpd		ymm0, ymm0, ymm4
		add		rdi, 32
		add		rsi, 32
		dec		ecx
		jmp		.quoziente

.riduzione:
		vaddpd		ymm0, ymm0, ymm1
		vaddpd		ymm2, ymm2, ymm3
		vaddpd		ymm0, ymm0, ymm2
		vextractf128	xmm1, ymm0, 1
		vaddpd		xmm0, xmm0, xmm1
		vhaddpd		xmm0, xmm0, xmm0	; XMM0[0] = somma totale

.resto:
		cmp		edx, 0
		je		.fine
		vmovsd		xmm4, [rdi]
		vmovsd		xmm5, [rsi]
		vmulsd		xmm4, xmm4, xmm5
		vaddsd		xmm0, xmm0, xmm4
		add		rdi, 8
		add		rsi, 8
		dec		edx
		jmp		.resto

.fine:
		vzeroupper
		ret

; ------------------------------------------------------------
; axpy_sub
; --------
; y = y - r * x   su n elementi:
;
;     y[i] = y[i] - r * x[i]          i = 0..n-1
;
; Prototipo C:
;     void axpy_sub(double* y, const double* x, double r, int n);
;
; Parametri:  RDI = y (in/out),  RSI = x,  XMM0 = r (i parametri floating-point
;             si passano in XMM0..XMM7, sez. 2),  EDX = n
;
; Tecniche: loop vectorization + loop unrolling (UNROLL = 4, 16 elementi per
; iterazione), ciclo quoziente a 4 elementi, ciclo resto scalare.
; Moltiplicazione e sottrazione sono separate (no FMA), come nel C: il
; risultato e' identico bit a bit.
;
; Registri usati: RCX, RDX, RSI, RDI e i registri YMM (modificabili senza ripristino).
; ------------------------------------------------------------
axpy_sub:
		vmovddup	xmm4, xmm0			; XMM4 = (r, r)
		vinsertf128	ymm4, ymm4, xmm4, 1	; YMM4 = (r, r, r, r)
		mov		ecx, edx
		shr		ecx, 4				; ECX = n / 16
		and		edx, 15				; EDX = n mod 16

.srotolato:						; 16 elementi per iterazione
		cmp		ecx, 0
		je		.quoziente_inizio
		vmovupd		ymm0, [rsi]
		vmulpd		ymm0, ymm0, ymm4	; r * x
		vmovupd		ymm1, [rdi]
		vsubpd		ymm1, ymm1, ymm0	; y - r * x
		vmovupd		[rdi], ymm1
		vmovupd		ymm2, [rsi+32]
		vmulpd		ymm2, ymm2, ymm4
		vmovupd		ymm3, [rdi+32]
		vsubpd		ymm3, ymm3, ymm2
		vmovupd		[rdi+32], ymm3
		vmovupd		ymm5, [rsi+64]
		vmulpd		ymm5, ymm5, ymm4
		vmovupd		ymm6, [rdi+64]
		vsubpd		ymm6, ymm6, ymm5
		vmovupd		[rdi+64], ymm6
		vmovupd		ymm7, [rsi+96]
		vmulpd		ymm7, ymm7, ymm4
		vmovupd		ymm8, [rdi+96]
		vsubpd		ymm8, ymm8, ymm7
		vmovupd		[rdi+96], ymm8
		add		rsi, 128
		add		rdi, 128
		dec		ecx
		jmp		.srotolato

.quoziente_inizio:
		mov		ecx, edx
		shr		ecx, 2				; ECX = (n mod 16) / 4
		and		edx, 3				; EDX = n mod 4

.quoziente:						; 4 elementi per iterazione
		cmp		ecx, 0
		je		.resto
		vmovupd		ymm0, [rsi]
		vmulpd		ymm0, ymm0, ymm4
		vmovupd		ymm1, [rdi]
		vsubpd		ymm1, ymm1, ymm0
		vmovupd		[rdi], ymm1
		add		rsi, 32
		add		rdi, 32
		dec		ecx
		jmp		.quoziente

.resto:
		cmp		edx, 0
		je		.fine
		vmovsd		xmm0, [rsi]
		vmulsd		xmm0, xmm0, xmm4
		vmovsd		xmm1, [rdi]
		vsubsd		xmm1, xmm1, xmm0
		vmovsd		[rdi], xmm1
		add		rsi, 8
		add		rdi, 8
		dec		edx
		jmp		.resto

.fine:
		vzeroupper
		ret

; ------------------------------------------------------------
; scale_div
; ---------
; Divide per uno scalare n elementi:
;
;     x[i] = x[i] / s          i = 0..n-1
;
; Prototipo C:
;     void scale_div(double* x, double s, int n);
;
; Parametri:  RDI = x (in/out),  XMM0 = s,  ESI = n
;
; Tecnica: loop vectorization (ciclo quoziente a 4 elementi + ciclo resto
; scalare). Si usa una vera divisione (VDIVPD / VDIVSD) e non la
; moltiplicazione per il reciproco, per ottenere gli stessi bit del C.
;
; Registri usati: RCX, RSI, RDI e i registri YMM (modificabili senza ripristino).
; ------------------------------------------------------------
scale_div:
		vmovddup	xmm4, xmm0			; XMM4 = (s, s)
		vinsertf128	ymm4, ymm4, xmm4, 1	; YMM4 = (s, s, s, s)
		mov		ecx, esi
		shr		ecx, 2				; ECX = n / 4
		and		esi, 3				; ESI = n mod 4

.quoziente:
		cmp		ecx, 0
		je		.resto
		vmovupd		ymm0, [rdi]
		vdivpd		ymm0, ymm0, ymm4
		vmovupd		[rdi], ymm0
		add		rdi, 32
		dec		ecx
		jmp		.quoziente

.resto:
		cmp		esi, 0
		je		.fine
		vmovsd		xmm0, [rdi]
		vdivsd		xmm0, xmm0, xmm4
		vmovsd		[rdi], xmm0
		add		rdi, 8
		dec		esi
		jmp		.resto

.fine:
		vzeroupper
		ret

; ------------------------------------------------------------
; transpose_m
; -----------
; Trasposta di una matrice r x k memorizzata row-major:
;
;     dst[jj*r + ii] = src[ii*k + jj]          ii = 0..r-1,  jj = 0..k-1
;
; (dst e' la matrice k x r, sempre row-major; dst e src non devono sovrapporsi).
;
; Prototipo C:
;     void transpose_m(double* dst, const double* src, int r, int k);
;
; Parametri:  RDI = dst,  RSI = src,  EDX = r,  ECX = k
;
; Si legge src in ordine sequenziale (riga per riga) e si scrive dst con passo
; r*8 byte. Il ciclo interno e' srotolato 4 volte (UNROLL = 4); le k mod 4
; colonne rimaste si trattano con un ciclo resto.
;
; Registri usati: RAX, RCX, RDX, RSI, RDI, R8, R9, R10, R11 e XMM0..XMM3.
; ------------------------------------------------------------
transpose_m:
		mov		r8d, edx
		shl		r8, 3				; R8 = r*8 = passo in byte in dst
		mov		r9d, 0				; R9D = ii (riga di src)

.righe:
		cmp		r9d, edx
		jge		.fine
		mov		rax, r9
		shl		rax, 3
		add		rax, rdi			; RAX = &dst[ii] (si scende di r elementi per colonna)
		mov		r10d, ecx
		shr		r10d, 2				; R10D = k / 4 iterazioni srotolate
		mov		r11d, ecx
		and		r11d, 3				; R11D = k mod 4

.colonne4:						; 4 elementi per iterazione
		cmp		r10d, 0
		je		.colonne1
		vmovsd		xmm0, [rsi]
		vmovsd		xmm1, [rsi+8]
		vmovsd		xmm2, [rsi+16]
		vmovsd		xmm3, [rsi+24]
		vmovsd		[rax], xmm0
		add		rax, r8
		vmovsd		[rax], xmm1
		add		rax, r8
		vmovsd		[rax], xmm2
		add		rax, r8
		vmovsd		[rax], xmm3
		add		rax, r8
		add		rsi, 32
		dec		r10d
		jmp		.colonne4

.colonne1:
		cmp		r11d, 0
		je		.prossima
		vmovsd		xmm0, [rsi]
		vmovsd		[rax], xmm0
		add		rsi, 8
		add		rax, r8
		dec		r11d
		jmp		.colonne1

.prossima:
		inc		r9d
		jmp		.righe

.fine:
		ret