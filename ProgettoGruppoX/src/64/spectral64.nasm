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