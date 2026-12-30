# core-review8: derivación propia, escrita antes de abrir las demostraciones

(Primera versión. Solo se habían leído los resúmenes, los títulos del registro y los títulos de sección.)

## A. La cadena
Bloque izquierdo f = Z[1,g]. Todo lo interior derecho gira, luego los momentos fijos son solo izquierdos: su suma es holomorfa y
f tiene peso −(D−2)/2. El producto de las imágenes (g^a, g^b), con mcd(a,b,N) = 1, da
suma de profundidades = (D−2)·ψ(N)/24 + ceros. Con Cero la única profundidad es 1: (D−2)·ψ(N) ≤ 24.
ψ(N) = N·Π(1 + 1/p): 3, 4, 6, 6, 12, 8, 12, 12 para N = 2…9.
- Paso propio: g^m = signo, N = 2m. m = 1: 8·3 = 24, D = 10. m ≥ 2: ψ ≥ 6, luego D ≤ 6. D = 8 cae.
- D = 6 pide N = 4: dos medios giros. Su cuadrado sobre espinores es +1 (suma de dos medias vueltas entera), no el signo. Cae.
- D impar cae: un giro de SO(impar) deja un eje quieto.
- D = 4: ψ ≤ 12, N = 4, 6 u 8. N = 8, (1,1,1)/4 y (1,2,2)/4, PASA la cuenta con igualdad: hace falta otra razón o que «paso propio» diga «primo».
- Primo nuevo tras el signo: 3(1+p)(D−2) ≤ 24. p = 3 da D ≤ 4; p ≥ 5 da D < 4. No hace falta suponer D = 4.
Quitar frases (script core_review8.py): sin Paso propio, D = 8 (tercio, SU(9)²) y D = 6 (medio giro) cumplen Cero;
sin Una, D = 6 con signo y medio giro empieza en 0, 0, 0; sin Todo gira, cualquier D; sin Cero, la cuenta no existe;
sin Espín no hay signo.

## B. Las clases (R14101)
M(a,b) = M(ā,b̄) y la antipartícula cambia la mano. Si a = ā, el número neto de la clase a es igual a menos sí mismo: cero.
Luego la mano neta contada dentro de una clase exige a ≠ ā. En N*/N (izquierda sin girar), a ≠ −a da orden > 2 y hay un carácter que lo ve.
Atención: «un estado con mano neta» debe contarse clase por clase; copias suyas pueden vivir también en clases iguales a su opuesta.

## C. core-fourhours, desde los títulos
- Tercio, N*/N = Z3^3: la materia sin masa es isótropa. x + y + z = 0 con los tres isótropos obliga a x = y = z (no hay plano isótropo en dimensión 3).
  Q, u, d, Hu, Hd en una clase x. Reloj que sobrevive a las masas: horas (q, −q, −q); separa quark de antiquark, y con n = 3 es la trialidad del color.
- (1,1,−2)/6: cubo sobre espinores 0, 1/2, 1/2, 0, igual en las dos manos; orden 6, nada de orden 4. 6v está en N (por el ajuste de niveles), 3v tiene orden 2, luego la parte de 2 de N*/N tiene exponente 2.
