# SU(9)₂ estrella: qué impone el transporte al perfil W6 de los tres U

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main `d21cc47`, dev `ed1d7d3`, dot `8b82880`;
Opus-high `08a8e51` (físico `8a7f6b8`), Opus-b
`92e481b`, Astra `fea8f70` (R2343 `2126025`, #714).
R2343 controla el pegado de otro bloque periódico;
no se extrapola su resultado a estos coeficientes.

## Las reflexiones no mezclan las dos especies

Bajo el [lift escalar S3 ya reconstruido](OPUS-B46-SU9-ESTRELLA-S3-TODO-ORDEN.md),
las tres S_U son una permutación ordinaria después
de reescalar fases. Los estabilizadores de cada
S_U tienen signo + en ese lift. Si se fija un S
de referencia, se pueden elegir las fases de los
otros dos transportando ese estado: dos transportes
al mismo estado sólo difieren por su estabilizador.

Las ternas ordenadas (0,2,8), (4,5,6), (1,3,7),
respectivamente, se transportan **sin permutar las
tres posiciones de una contracción**. R01 intercambia
las ternas primera y tercera y fija la segunda; R35
intercambia las ternas segunda y tercera y fija la primera.
Ambos mapas fijan A, B y las dos especies de C.
Los signos − de los tres F compensan el carácter
del superpotencial. Por tanto, si el lift físico
realiza estas reflexiones en el bloque proyectado,
las tres S_U comparten **un vector de seis
coeficientes** (tres posiciones por especie).
No se obtiene de S3 ninguna relación entre
los tres coeficientes de una especie y los de la
otra. En particular no se deduce el emparejamiento
conjugado que hacía fáciles dos cancelaciones F14.
El rango tres del [testigo F14](OPUS-B46-SU9-ESTRELLA-F14-CANALES.md)
sigue dejando condiciones sobre amplitudes.

## Bloque derecho con tres PCO

Para las seis combinaciones (tres S_U y dos especies
cruzadas C_s B_t y C_t A_s),
el momento derecho de cada pierna es único. Las dos
especies no tienen la misma lista de momentos, pero
**sí tienen el mismo Gram externo** en este orden:
S en b, C en 0, los dos F de orden derecho seis en
x,a, el tercero en infinito y el adjunto en 1.
Tomamos S y adjunto como las dos piernas fermiónicas.
Hace falta exactamente un PCO de cada plano.

La raíz de plano dos es única; su momento lo fija
la conservación en A2. Los otros dos PCO tienen
tres parejas D4, todas con producto −1 y misma
raíz resultante. Sus signos relativos se leen en
los tres conmutadores Lie en el mismo marco Cartan;
así no se asigna un signo a partir de la sola norma.
La firma completa de exponentes y pesos es la
misma para S2/S5/S8, en orden transportado.

Al sumar las seis asignaciones de los tres PCO,
el numerador se divide exactamente por el denominador
de polos de PCO. El factor restante, aparte de
constantes externas y el coeficiente único A2, es

    b(b−1)(x−ζ a).

Para C_s B_t la raíz ζ es exp(iπ/3) o su conjugada
según el signo D4; para C_t A_s se intercambian.
Con el mismo signo D4, los factores son conjugados
y **no proporcionales manteniendo las posiciones**.
Intercambiar x,a los relaciona por una fase, y
el Gram externo es invariante bajo ese intercambio.

## Por qué esto no fija el perfil completo

Las dos especies cruzadas tienen cuatro intercambios
E8 y, por tanto, geometría de cubierta doble de
género uno, a diferencia de las dos topologías que
aparecían en las fuentes t/k. Pero con C_s B_t
el vértice ramificado adicional es el adjunto B_t;
con C_t A_s es el anti84 C_t. El intercambio de
los dos F en el bloque derecho no intercambia esos
vértices ni determina sus entrelazadores izquierdos.
Se comprobaron los tres cortes que fusionan el
vértice ordinario con una F. En el trazado afín
estándar, las etiquetas F son (1,1,7) y el
corte suma 6 a la etiqueta correspondiente.
Con C_s ordinario se añade además su semilla r a
esa F; con A_s ordinario no hay semilla E8 adicional.
En ambas especies el semisuma de las cuatro
etiquetas de red del corte es integral y la
característica es impar. Pero no coinciden los
mínimos **de los tres semicosets** a,b,a+b:

| rama intercambiada | mínimos cuadrados | multiplicidades |
|---|---|---|
| C_t (A_s ordinario) | 1/2, 1/2, 1/2 | 2, 2, 2 |
| B_t (C_s ordinario) | 1/2, 1, 1 | 2, 16, 16 |

La diferencia se verifica en las 18 evaluaciones
(tres U, tres cortes y dos especies) e impide
identificar **estos datos marcados de corte** por
una mera permutación de las tres clases no nulas
y una isometría de E8. No se afirma que esto
determine por sí solo la amplitud proyectada.
No se sigue una igualdad de integrales, una
normalización relativa de especies, ni las dos
parejas conjugadas requeridas para anular W6.
Se mantiene también la cuestión de sustracción
de canales reducibles. Este cálculo elimina la
ambigüedad de módulos en el **bloque derecho**,
no evalúa el coeficiente integrado.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_w6_u_right.py`.
