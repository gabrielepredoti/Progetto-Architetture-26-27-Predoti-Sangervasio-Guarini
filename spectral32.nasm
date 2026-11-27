%include "sseutils32.nasm"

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
;     void distrow(const float* DS, const float* pi, int N, int D, float* out);
;
; Parametri (convenzione System V AMD64, cfr. C_calling_conventions):
;     RDI = DS   (N x D float, row-major)
;     RSI = pi   (punto di riferimento, D float)
;     EDX = N
;     ECX = D
;     R8  = out  (N float)
;
; Per ogni riga del dataset il ciclo vettoriale elabora 4 coordinate per
; volta (SSE); le D mod 4 coordinate rimanenti sono trattate in modo
; scalare. Le righe non sono necessariamente allineate a 16 byte (lo sono
; solo se D e' multiplo di 4), quindi si usa MOVUPS.
; Usa solo registri che la funzione chiamata puo' modificare liberamente
; (RAX, RCX, RDX, RSI, RDI, R8-R11, XMM0-XMM15): nessun registro da salvare.
; ------------------------------------------------------------
distrow:
		; i parametri interi a 32 bit hanno la parte alta del registro
		; indefinita: la azzero scrivendo la parte bassa su se' stessa
		mov		edx, edx			; RDX = N
		mov		ecx, ecx			; RCX = D
		mov		r9d, ecx
		and		r9d, -4				; R9  = D arrotondato per difetto a multiplo di 4
		lea		r11, [rcx*4]		; R11 = lunghezza di una riga in byte (D*4)

.riga:							; per ogni punto j del dataset
		test		rdx, rdx
		jz		.fine
		xorps		xmm0, xmm0		; accumulatore: 4 somme parziali
		xor		r10, r10			; R10 = t = indice della coordinata

.vettoriale:					; 4 coordinate per iterazione
		cmp		r10, r9
		jae		.riduzione
		movups		xmm1, [rsi + r10*4]	; pi[t..t+3]
		movups		xmm2, [rdi + r10*4]	; DS[j*D + t .. t+3]
		subps		xmm1, xmm2		; differenze
		mulps		xmm1, xmm1		; quadrati
		addps		xmm0, xmm1		; accumula
		add		r10, 4
		jmp		.vettoriale

.riduzione:						; somma orizzontale dei 4 elementi di xmm0
		movhlps		xmm1, xmm0		; xmm1 = [x2, x3, -, -]
		addps		xmm0, xmm1		; xmm0 = [x0+x2, x1+x3, -, -]
		movaps		xmm1, xmm0
		shufps		xmm1, xmm1, 0x55	; xmm1 = [x1+x3, ...]
		addss		xmm0, xmm1		; xmm0[0] = x0+x1+x2+x3

.coda:							; le D mod 4 coordinate rimaste, una alla volta
		cmp		r10, rcx
		jae		.scrivi
		movss		xmm1, [rsi + r10*4]
		subss		xmm1, [rdi + r10*4]
		mulss		xmm1, xmm1
		addss		xmm0, xmm1
		inc		r10
		jmp		.coda

.scrivi:
		movss		[r8], xmm0		; out[j]
		add		r8, 4
		add		rdi, r11			; prossima riga del dataset
		dec		rdx
		jmp		.riga

.fine:
		ret
