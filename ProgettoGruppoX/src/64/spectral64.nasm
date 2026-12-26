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