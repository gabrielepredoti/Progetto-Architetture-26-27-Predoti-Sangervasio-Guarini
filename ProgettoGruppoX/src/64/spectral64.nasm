%include "sseutils64.nasm"

default rel

section .data			; Sezione contenente dati inizializzati

section .bss			; Sezione contenente dati non inizializzati

section .text			; Sezione contenente il codice macchina

; ------------------------------------------------------------
; Funzioni
; ------------------------------------------------------------

global distrow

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
; Tecnica: loop vectorization con AVX (dispensa SSE/AVX, sez. 7-8 e Tecniche
; HW, sez. 1.1). Con i double un registro YMM contiene p = 4 elementi.
; Per ogni riga del dataset:
;   - ciclo quoziente: D/4 iterazioni, 4 coordinate per volta; le differenze
;     al quadrato si accumulano in un accumulatore packed (YMM0);
;   - riduzione dell'accumulatore: VEXTRACTF128 porta la meta' alta di YMM0
;     in XMM1, VADDPD le somma alla meta' bassa, VHADDPD somma i due double
;     rimasti;
;   - ciclo resto: le D mod 4 coordinate rimaste, una alla volta (SD).
; Le righe non sono necessariamente allineate a 32 byte (lo sono solo se
; D e' multiplo di 4), quindi si usa VMOVUPD al posto di VMOVAPD.
;
; Il puntatore al dataset (RDI) viene fatto avanzare insieme alla scansione:
; dopo D elementi punta gia' all'inizio della riga successiva.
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
		shr		r9d, 2				; R9D  = D / 4  (iterazioni del ciclo quoziente)
		mov		r11d, ecx
		and		r11d, 3				; R11D = D mod 4 (iterazioni del ciclo resto)

.riga:							; per ogni punto j del dataset
		cmp		edx, 0				; EDX = punti ancora da elaborare
		jle		.fine
		vxorpd		ymm0, ymm0, ymm0	; accumulatore: 4 somme parziali = 0
		mov		rax, rsi			; RAX = puntatore alla coordinata corrente di pi
		mov		r10d, r9d			; R10D = contatore del ciclo quoziente

.quoziente:						; 4 coordinate per iterazione
		cmp		r10d, 0
		je		.riduzione
		vmovupd		ymm1, [rax]		; pi[t..t+3]
		vmovupd		ymm2, [rdi]		; DS[j*D + t .. t+3]
		vsubpd		ymm1, ymm1, ymm2
		vmulpd		ymm1, ymm1, ymm1
		vaddpd		ymm0, ymm0, ymm1
		add		rax, 32
		add		rdi, 32
		dec		r10d
		jmp		.quoziente

.riduzione:						; somma orizzontale dei 4 double di YMM0
		vextractf128	xmm1, ymm0, 1		; XMM1 = double 2,3 di YMM0
		vaddpd		xmm0, xmm0, xmm1	; XMM0 = (s0+s2, s1+s3)
		vhaddpd		xmm0, xmm0, xmm0	; XMM0[0] = s0+s1+s2+s3
		mov		r10d, r11d			; R10D = contatore del ciclo resto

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
