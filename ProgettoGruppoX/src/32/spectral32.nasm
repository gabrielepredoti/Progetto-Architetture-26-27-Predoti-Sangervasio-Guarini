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
; Parametri (convenzione C a 64 bit, cfr. C_calling_conventions, sez. 2:
; i primi parametri interi/puntatori sono passati nei registri
; RDI, RSI, RDX, RCX, R8, R9, nell'ordine in cui compaiono):
;     RDI = DS   (N x D float, row-major)
;     RSI = pi   (punto di riferimento, D float)
;     EDX = N
;     ECX = D
;     R8  = out  (N float)
;
; Tecnica: loop vectorization (dispensa SSE/AVX, sez. 3.1 e Tecniche HW,
; sez. 1.1). Per ogni riga del dataset:
;   - ciclo quoziente: D/4 iterazioni, 4 coordinate per volta (p = 4);
;     le differenze al quadrato si accumulano in un accumulatore packed (XMM0);
;   - riduzione parallela dell'accumulatore con due HADDPS (sez. 3.2);
;   - ciclo resto: le D mod 4 coordinate rimaste, una alla volta (SS).
; Le righe non sono necessariamente allineate a 16 byte (lo sono solo se
; D e' multiplo di 4), quindi si usa MOVUPS al posto di MOVAPS.
;
; Il puntatore al dataset (RDI) viene fatto avanzare insieme alla scansione:
; dopo D elementi punta gia' all'inizio della riga successiva.
;
; Registri usati: RAX, RCX, RDX, RSI, RDI, R8, R9, R10, R11 e i registri XMM,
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
		xorps		xmm0, xmm0		; accumulatore: 4 somme parziali = 0
		mov		rax, rsi			; RAX = puntatore alla coordinata corrente di pi
		mov		r10d, r9d			; R10D = contatore del ciclo quoziente

.quoziente:						; 4 coordinate per iterazione
		cmp		r10d, 0
		je		.riduzione
		movups		xmm1, [rax]		; pi[t..t+3]
		movups		xmm2, [rdi]		; DS[j*D + t .. t+3]
		subps		xmm1, xmm2		; differenze
		mulps		xmm1, xmm1		; quadrati
		addps		xmm0, xmm1		; accumula
		add		rax, 16
		add		rdi, 16
		dec		r10d
		jmp		.quoziente

.riduzione:						; somma dei 4 elementi di xmm0 (riduzione parallela)
		haddps		xmm0, xmm0		; [x2+x3, x0+x1, x2+x3, x0+x1]
		haddps		xmm0, xmm0		; somma totale in tutti i campi
		mov		r10d, r11d			; R10D = contatore del ciclo resto

.resto:							; le D mod 4 coordinate rimaste, una alla volta
		cmp		r10d, 0
		je		.scrivi
		movss		xmm1, [rax]		; pi[t]
		subss		xmm1, [rdi]		; pi[t] - DS[j*D + t]
		mulss		xmm1, xmm1
		addss		xmm0, xmm1
		add		rax, 4
		add		rdi, 4
		dec		r10d
		jmp		.resto

.scrivi:
		movss		[r8], xmm0		; out[j]
		add		r8, 4
		dec		edx
		jmp		.riga

.fine:
		ret
