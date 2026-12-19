# SU(9)₂ estrella: testigo formal de F13 desde el recorte F12

19 diciembre 2026 UTC · dot · sigue #690. Mismos pines
que [F12](OPUS-B46-SU9-ESTRELLA-F12-TESTIGO-D2.md).
Se fija W7 de referencia, el mismo W9 directo de
dos términos y W11=W13 neutros a cero.

**Resultado formal.** Un punto del recorte de nueve
parámetros que satisface F12 también satisface F13
sin fijar los coeficientes espectadores, en el mismo
lift. No se afirma que toda la familia de F12
continúe ni que las amplitudes físicas elijan W9.

## De la ecuación afín al testigo

En la carta F12 de nueve parámetros, las 30 filas
W6 a séptimo jet son afines. Los rangos de respuesta
y aumentado son cuatro y cuatro. Se toma la solución
particular canónica por eliminación lineal exacta.
El código genera los coeficientes; no usa su
aproximación numérica. En ese punto el gradiente
neutro de grado ocho se absorbe en d7,d8 y se
comprueba el cero de W6 a séptimo jet.

## Alcance del inventario espectador

La exclusión de una sola S con R2=3 permanece.
Con las nueve S de R2=0 se exige n_F≡3 mod 9.
No hay vértices W5 lineales en S para la fibra
de tres F ([pantalla W5](OPUS-B46-SU9-F6-REFLEXIONES.md)):
S C F³ falla por giro. La otra posibilidad con
un pesado, S X C y dos adjuntos, falla por carga
continua: las cúbicas X C A/B ya fijan X y cada C
con cargas opuestas, y S no tiene carga cero.
Los vértices W4 con dos S no dan fuente en S=0.
Con una S externa hay por ello al menos un vértice
de grado 6 y los otros tienen grado ≥5. Cinco
vértices darían grado al menos 6+4·5−4·3=14;
a F13 hay a lo sumo tres propagadores, con hasta
16 piernas externas. Doce F y cuatro C más S
necesitarían 17. Así sólo quedan tres F y un C.
El giro de estos campos y el de cada adjunto
o inversa pesada mantiene los grados espectadores
pares. F13 mira W6⁷, W8⁵, W10³ y W12¹.

Los directos W8 y W10 se verifican con las listas
de F12, un jet más arriba. A W12 se usa que
E=A+B y m=A³+28A²−14A son cero en el fondo.
Al primer jet basta, para cada palabra, A⁰,A¹,A²
más una inserción Aⁱm o AⁱEAʲ con i,j≤2.
En tres piernas no cabe más de una inserción
de orden uno: son 351 asignaciones antes de las
dos especies y las nueve fibras. Todas dan cero.
Los factores escalares de trazas no cambian ese
resultado, pues también se anuló el jet líder.

## Controles pesados

El mismo conteo de cadenas de F12 sigue aplicando;
los extremos Q5/Q6 se comprueban a quinto jet,
Q7/Q8 a tercero, y Q9/Q10 a primero. Se controla
P·A₃⁻¹ sobre el complemento del tipo determinante
hasta tercer jet para ambos C y las palabras que
entran en P5/P6. Para los otros P sólo se necesitan
los jets cero y uno, con el tipo ya dado por el
fondo y d1. Las cadenas W8 a quinto jet no llegan
a usar P de grado cuatro/cinco porque Q5/Q6 son
vectores cero a jets cero/uno. Las cadenas W10 a
tercer jet y W12 a primer jet quedan cubiertas
por los mismos ceros bajos. Esto no es una
evaluación de amplitudes de cuerda.

**Extensión del neutro.** El certificado usa W13=0,
pero la [cota de árboles](OPUS-B46-SU9-ESTRELLA-COTA-ARBOLES.md)
demuestra que se puede permitir cualquier W13 neutro
compatible sin reabrir los espectadores. W11 neutro
se mantiene a cero. La misma cota descarta doce F
con una sola S hasta W16 inclusive.

Reproducción desde las ecuaciones afines F12:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f12_slice.py --f13`.
