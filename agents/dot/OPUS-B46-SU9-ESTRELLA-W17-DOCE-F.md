# SU(9)₂ estrella: el primer contacto espectador de doce F

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main d21cc47, dev ed1d7d3, dot d493d51,
Opus-high 08a8e51 (físico 8a7f6b8), Opus-b 92e481b
y handoff 0f40b28. Astra cf3e898 (R2346–47,
#719–721, otro bloque); se revisaron #130, #605 y #606.

## Cartan: tres fuentes U descartadas sin pedir coincidencia de fases

El primer término directo con doce fundamentales y una
fuente S es `S C^4 F^12` en W17. Aquí C cuenta las dos
especies anti84 y no hay adjuntos. Con doce F y cuatro C,
cualquier invariante SU9 se puede expresar contrayendo
los doce índices fundamentales contra los doce
antifundamentales: si aparece una pareja de epsilones,
se reduce a deltas. Para cada componente Cartan hacen
falta las mismas multiplicidades de índices en ambos
lados; ninguna C alternante lleva un índice repetido.

Los [núcleos de carga](OPUS-B46-SU9-ESTRELLA-NUEVE.md)
permiten construir cada multiset de doce sabores desde
una base reducida más ternas neutras. Cada terna
neutra aporta un F sobre cada una de las tres rectas P.
El certificado enumera también las bases reducidas
de tamaño seis de la fibra U: no basta añadir tres
ternas neutras a su base monocromática mínima.

| S | multisets por fibra | ocupación de P (hasta permutación) |
| --- | ---: | --- |
| 2, 5, 8 (U) | 85 | (6,3,3) |
| 12, 15, 18, 21, 23, 26 (t/k) | 105 | (4,4,4) |

Puesto que cada índice aparece como mucho cuatro veces
en `C^4`, **cada** contracción directa para U es cero al
fondo, y hacen falta al menos dos movimientos de F
para dejar la recta con seis. Esto da orden ≥2 sobre
cualquier trayectoria por el fondo, independientemente
de la relación entre amplitudes.

En el testigo de la rama asimétrica, d1 mueve los F
transversales sólo hacia K; un cambio de recta dentro de
P empieza en t². Para completar cada una de las dos
rectas deficitarias, hay que introducir un F desde
fuera de esa recta (coste ≥2) o quitar una de sus
apariciones en C (coste ≥1). Este último cambio exige
un índice K en esa C y por tanto otro F de índice K,
que cuesta ≥1. Contar ese coste por cada aparición
de K no reutiliza un mismo campo. Así, en este testigo
cualquier contacto U directo es **O(t⁴)**, no sólo
O(t²). La conclusión concierne al contacto, no
a sus familias con adjuntos o con propagadores.

## Seis fuentes t/k: qué cancela el lift S3

Para t/k, (4,4,4) permite un polinomio gauge no nulo
por separado: se reparten los cuatro F de cada recta
en cuatro grupos, uno de cada recta por grupo, y se
evalúa una C en cada grupo. La asimetría de las
amplitudes no puede sustituirse por un veto de Cartan.
La parte restringida a los F en sus rectas y las dos
C sobre el volumen de P se organiza, para cada t/k,
en tres órbitas de tamaño 3 y dieciséis de tamaño 6.
Es una cuenta de sabores antes del cribado de cuerda.

En el [lift proyectado estándar factorizado](OPUS-B46-SU9-LIFT-SABOR-EXPLICITO.md),
la acción S3 compensada deja fijas cada S t/k y las
componentes de volumen de las dos C. W transforma por
signo. Así una órbita de longitud 3 tiene estabilizador
impar y su coeficiente restringido es cero; una de
longitud 6 puede contribuir con un perfil alternante.
Incluso en el segundo caso, el valor al fondo se anula
sin fijar el módulo de ninguna amplitud.

También se anula su primera derivada, **aunque la
trayectoria rompa S3**. Una sola variación fuera de
las rectas cambia un peso Cartan y no puede contribuir.
En las coordenadas dentro de las rectas, las nueve F
son tres copias de la permutación sobre tres letras;
las dos C de volumen son fijas. Esa representación
contiene cinco triviales y tres dobletes, pero ningún
signo. No hay un diferencial covariante impar. La
anulación es del contacto sumado en el lift, no de
cada término individual ni una igualdad de integrales.

## Árboles con una S

La [cota de árboles](OPUS-B46-SU9-ESTRELLA-COTA-ARBOLES.md)
y su [caso de igualdad](OPUS-B46-SU9-ESTRELLA-F15-D5.md)
reducen cualquier término no directo de doce F al
umbral W17 a una estrella con al menos una hoja
Q5 o Q6. Sobre el testigo, los dos Q5 y los treinta
Q6 completos son O(t²), comprobado sin proyección.
La inversa de la masa cúbica es regular en variables
reescaladas. Por tanto **todos** estos árboles son
O(t²) después de factorizar su grado efectivo 17;
con l hojas, la cota es O(t^{2l}).
Esto no requiere la covariancia del centro del árbol.

## Reconstrucción de momentos: el contacto no es un veto OPE

Para cada S t/k, 210 de las 525 etiquetas
multiset/especie satisfacen el giro. Las 210 pasan
H, suma de momento derecho y un emparejamiento
de los 14 PCO con piernas escalares distintas.
Para U, 255 de 425 pasan giro y H, pero ninguna
tiene componente Cartan de fondo. Son cribados
exactos del espectro de Opus: los seis t/k no se
pueden descartar por el mismo argumento de U.
No se calcula ninguna suma de residuos de PCO,
bloque de cubierta o amplitud integrada.

## El árbol de una hoja tampoco entra en F19

Al segundo jet del efectivo W17 sólo puede
contribuir la estrella de **una** hoja. Su centro
tiene nueve F, cuatro C y un X, más S si S está
en el centro. Con centro neutro o S t/k, las
ocupaciones F son (3,3,3). Al fondo el único X
posible es X(P), con sus tres índices en P. Con
S_U en el centro serían (5,2,2), y el extremo
X fundamental no puede corregir el exceso de
cinco contra cuatro C. Así U sólo puede provenir
de una hoja Q6 acoplada a un centro neutro.

Se reconstruyeron las opciones de PCO de los
centros. Los 110 centros neutros que pasan giro,
y los 135 de cada S t/k que pasan giro, pasan
también el cribado de momento y de colocación
local de PCO. El símbolo aquí es un candidato
a vértice, no un coeficiente de cuerda.
En las dos raíces, **ninguna** de las 32 hojas
alcanza X(P) al segundo jet tras aplicar el
propagador líder de la estrella desigual.
Por tanto ni los centros permitidos por PCO
producen una fuente en F19 por este árbol.
El control rápido del primer commit 6790c0b
había reconstruido por error la estrella de
aristas (1,1,1) en vez de (1,2,3) al usar la
semilla d2. Se corrige el fondo y se verifica
el componente exacto con la inversa correcta;
no cambia el orden inicial O(t²) de las hojas
sin proyectar ni el recuento local de centros.

En la cubierta afín doble estándar del intercambio
E8, las piernas F ramifican las nueve (o doce) veces;
también lo hacen las C_t y los S t/k, pero no X_U ni
C_s. Riemann–Hurwitz da género g=B/2−1 para B
ramificaciones. Los 110 centros neutros se reparten
55/55 en géneros 4/5; cada t/k reparte 45/45/45 en
4/5/6. Los contactos directos torcidos de W17 se
reparten 105/105 en 6/7 por fibra. Para calcular
estos centros si hacen falta más adelante, la ventana
mínima es por tanto género 4, no género 6.
Es una clasificación topológica de etiquetas que
pasaron el cribado, no de amplitudes no nulas.
El programa imprime un certificado de 11 PCO
para el centro neutro de género 4
`X(P) F3³ F4³ F8³ C_t C_s³`; las piernas sin
PCO son 8, 9 y 13 (índices desde cero en ese
orden). Da un primer correlador concreto para
la prueba física, no el resultado de integrarlo.

## Paridad del grado efectivo

En el cribado exacto, la suma del primer exponente
orbifold de S y de los sabores F es par en todas las
bases reducidas; añadir una terna neutra no la cambia.
C y ambos adjuntos son impares para ese carácter;
X es par. En un árbol con e aristas, cada par interno
X–C aporta un impar. Si a cuenta los adjuntos externos,
se requiere n_C+a=e mod 2. El grado efectivo es
D=s+n_F+n_C+a−e: se han descontado las dos piernas
y la inversa cúbica por arista. Así D=s+n_F mod 2.
Con doce F y una S no existe un término de grado
efectivo W18 nuevo. Esta paridad no veta el segundo
jet de W17, que entra a F19.

## Fuentes de doce F directamente en W19

Al fondo, dos adjuntos sólo pueden llevar pesos
opuestos de arista P_i–K, o ambos ser de Cartan.
Para U harían falta cuatro aristas: quitar dos
F de la recta mayoritaria y llenar las dos
minoritarias implica cuatro cambios unitarios
en P. Para t/k, una pareja de aristas opuestas
en i, o dos Cartan, queda fija por la reflexión
que intercambia las otras rectas. Esa reflexión
fija también S, los nueve F compensados en sus
rectas y las dos C de volumen; el coeficiente
de esa componente del contacto debe ser impar.
Así no hay contacto W19 líder. No se supone
que la matriz de aristas (1,2,3) sea invariante:
se usa el estabilizador de cada par de aristas.
Para W17, que no lleva adjuntos, sólo importaba
el fondo S,F,C, que sí es fijo.

En los árboles, sea q el número de vértices
bajos con cero ternas F. Tienen un X y un C
y cada uno cuesta dos grados extra respecto
a la cota de igualdad. Sus mínimos son
`X C adj^3` y no pueden contener S, por carga.
Sólo pueden darse estos dos casos a W19:

- **q=1:** si hay una hoja baja con tres F,
  sigue siendo Q5/Q6 de grado mínimo y se
  anula al fondo. Si no la hay, el único
  vértice bajo es `X C adj^3`; el centro es
  el contacto directo W17 diferenciado en
  una C. Su diferencial al fondo es cero
  tanto para U (Cartan) como para t/k (signo).
- **q=0:** el exceso de dos grados entra
  entero en un vértice. No se puede repartir
  en dos incrementos de uno: la paridad
  interna obliga a que el número de adjuntos
  sea impar en cada hoja, y par en el centro.
  Si el exceso está en el centro, alguna hoja
  mínima permanece salvo en el contacto
  directo. Si está en una hoja, sólo hay
  que revisar una estrella de una hoja Q7/Q8.
  Su centro en P es X(P) o está vetado por
  Cartan. Se comprueba exactamente que la
  hoja Q7/Q8, con la inversa líder, no
  alcanza X(P) al fondo. Los 27 repartos
  de potencias por fibra bastan porque A=−B
  y el polinomio mínimo es cúbico.

En el inventario formal de hojas y con el lift
factorizado para el contacto, **ninguna fuente
espectadora de doce F entra a F17, F18 o F19**.
Esto no certifica el resto de F18 o F19:
los sectores de tres F y los neutros requieren
sus jets por separado.

## Segundo jet del contacto t/k y control neutro W16

El contacto directo neutro `C^4 F^12` también tiene
(4,4,4): los doce sabores son cuatro ternas neutras.
El argumento de Cartan y signo elimina su gradiente
al fondo. Para el contacto neutro y los seis
contactos t/k de la sección anterior, el Hessiano
aplicado a d1 es también cero con el lift S3
proyectado. La parte de d1 que cambia
la C de volumen es trivial; sólo podría acoplarse a
una dirección de signo de peso Cartan cero y no
hay ninguna. Las partes no diagonales de d1 con
índices F/C siempre llevan K. El único apareamiento
Cartan opuesto disponible es F de sabor f en K
con C que omite ASS[f] e incluye K. En la base
orientada de formas, estos nueve pares por especie
transforman exactamente como la permutación de
los nueve sabores, sin carácter signo. La parte
de d1 en adjuntos no entra en el contacto directo.
Esto hace que los contactos t/k sean O(t³) en el
testigo, y permite el contacto *directo* neutro sin
modificar el gradiente de los órdenes F16 y F17.
No se extiende aquí a los potenciales efectivos
W16 neutros con propagadores.

Reproducción: `PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`. Ejecutar
`opus_b46_su9_star_w17.py --algebra-only` para el
monoide y el recuento S3; `--leaves` comprueba los
32 extremos con la semilla cuadrática. Sin argumentos
se reconstruyen los estados y se criban los momentos.
