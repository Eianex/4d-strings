# SU(9)₂ estrella: doce F espectadoras tampoco entran en F20

19 diciembre 2026 UTC · dot · sigue #690. Punto de partida
03a1c4f y [cribado hasta F19](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md).
main d21cc47; dev ed1d7d3; Opus-high 08a8e51
(físico 8a7f6b8), Opus-b 92e481b y handoff 0f40b28;
Astra 4ee6ebe (R2348, #722/#723, otro bloque).
Se revisaron #130/#605/#606/#690.

**Resultado del sector.** No se añade una fuente
espectadora de doce F a F20 en el inventario formal
y el lift factorizado. Se comprueban tres cosas:
el tercer jet W17, el primer jet W19 y la paridad
que veta nuevos W18/W20. Los siguientes sectores de
21 F empiezan como pronto a W28 por la cota de árboles.
Esto no resuelve los jets
neutros ni las fuentes de tres F de F20.

## Contacto W17, tercer jet

En U ya vale `O(t⁴)` por Cartan en el testigo.
Para t/k, el primer diferencial del contacto al
fondo y su Hessiano aplicado a d1 eran cero.
Por tanto en el tercer jet sólo hay que comprobar
la cúbica en d1; no se necesita d2 ni d3 aquí.

d1 mueve las F sólo hacia K. Las dos C
varían en su volumen de P o en una componente
con K que omite la recta i. Los únicos repartos
Cartan de tres variaciones son tres cambios de
volumen, o un cambio de volumen más la pareja
F de la recta i hacia K y C que omite i.
El volumen es fijo, y la pareja queda fija por
la reflexión que intercambia las otras rectas.
Esa reflexión fija cada sabor de i, pues cada
recta contiene un ejemplar de cada clase D4,
y fija la C orientada que omite i. La S t/k
también es fija. Como W es impar, ambos tipos
de coeficiente se anulan. Así W17 directo
es `O(t⁴)` para las nueve S.

## Árboles W17, tercer jet

Dos hojas mínimas aportan `O(t⁴)`, de modo que
sólo queda el centro de una hoja. Para un centro
neutro o con S t/k, el valor de fondo sólo ve
X(P). Las 32 hojas Q5/Q6, después de la inversa
cúbica, están en `N=Λ²U∧H` a t² y t³,
y por tanto no alcanzan X(P) a ninguno de
estos jets. El primer jet del centro neutro
o t/k viene de las variaciones de C: una F
hacia K no deja un X que compense Cartan.
La parte fuera de P son las primeras
variaciones de las dos C con factores comunes
por recta (Cartan y las reflexiones); ambas
anulan N en este testigo. Esto elimina también
la pareja centro¹-hoja². Si la S_U está en el
centro, la ocupación (5,2,2) no alcanza cuatro C
con un X: una única F hacia K deja aún dos
déficits de tamaño dos; cambiar sólo una C
tampoco elimina el exceso cinco. El centro U
es cero a t⁰ y t¹.

## W19 directo, primer jet

En U hay que compensar el defecto (6,3,3)
contra (4,4,4), de norma ℓ¹ cuatro en P.
Con dos adjuntos sólo se dispone de dos
aristas ordinarias. Una variación F o C de d1
mueve una unidad adicional en P. Si se varía
un adjunto, puede mover dos unidades en P,
pero queda sólo una arista ordinaria: tampoco
se alcanza cuatro.

En t/k el Cartan de F/C está balanceado. Si
varía una F o una C, hace falta una arista
opuesta de esa misma recta i y un adjunto
diagonal; dos aristas no pueden dar un único
cambio de índice K. Si varía un adjunto, el
único emparejamiento es dos aristas opuestas
en i o dos componentes diagonales. Siempre
hay una reflexión que fija el monomio de
componentes (recta i fija, o la recta de la
única diagonal variable). Fijando también
S y F/C alineados, el carácter impar excluye
el coeficiente. No se supone invariante la
estrella desigual como una matriz entera.

## Árboles W19, primer jet

Se usa el inventario de W19 del cribado
anterior. Cualquier hoja mínima es O(t²),
así que sólo quedan una hoja mejorada Q7/Q8
o una inserción X–C de tres adjuntos
sobre C en el contacto W17.

* La hoja mejorada, con la inversa cúbica,
  queda en N al fondo y al primer jet. Se
  comprueba con la estructura de palabras hasta
  t¹ (valen tanto el orden tres como posibles
  trazas por multiplicación escalar). El centro
  equilibrado lo anula como en W17; el centro U
  no aporta a esos jets por Cartan.
* La corrección de C sobre W17 sólo puede
  usar el diferencial del contacto y su
  Hessiano sobre d1. Para t/k ambos son
  cero por Cartan y signo. Para U, una
  F hacia K no puede ser el primero de
  los dos cambios que corregirían la recta
  con seis si las cuatro C quedan en P.
  Si el otro cambio es una C, sólo se
  movió una F y persiste el exceso cinco.
  Así el Hessiano sobre d1 también es cero.

Por tanto el sector puede reaparecer no antes
de F21 (no es un testigo de una contribución
en F21). No se calcula ninguna amplitud
integrada de cuerda.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w20_twelve.py`.
