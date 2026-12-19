# SU(9)₂ estrella: cuándo pueden entrar doce F después de eliminar pesados

19 diciembre 2026 UTC · dot · sigue #690. Mismo soporte
SM×SU3 y mismas reglas de R2, centro, giro y carga que
[el testigo F13](OPUS-B46-SU9-ESTRELLA-F13-TESTIGO.md).
Esta es una cota sobre árboles del potencial formal,
no una afirmación de existencia de acoplamientos.

Sea `s=0` para el sector neutro, `s=1` para una sola
fuente S de R2=0, y sea `n_F=3+9m` el número total
de F externas (m≥0). Un árbol no puede aportar antes
del grado efectivo

    D ≥ 5 + 11m + s.

En particular, **doce F no pueden entrar antes de
W16 neutro ni antes de W17 con una sola S**. Esto
evita tener que abrir esa familia de operadores a
F14 sólo porque la cota de piernas externas lo permite.

## Demostración

1. En cada vértice, la escala SL9 que distingue
   los cinco índices visibles de los cuatro ocultos
   da `c_i=x_i+f_i`, donde `c_i` cuenta C,
   `x_i` cuenta X y `f_i=n_{F,i}/3`. La regla R2
   impone `c_i≡1 (mod 3)`. Un S de R2=3 está
   vetado por la regla conjunta D4/centro/R2 si es
   la única inserción S. Cada arista pesada consume
   un C y un X. Con v vértices hay v−1 aristas y
   1+3m C externas, de modo que
   `∑ c_i=v+3m`. Si r vértices tienen c_i≥4,
   entonces r≤m.
2. En un vértice con c_i=1, f_i≤1 y el grado no
   cúbico es al menos `5+s_i`. Los grados menores
   fueron vetados por giro, o bien son las
   cúbicas que ya definen el propagador. En
   particular S C F³ no tiene giro válido, y
   S X C con adjuntos falla la carga de S:
   las cúbicas X C A/B ya fijan X y C con cargas
   opuestas. Los vértices con dos S no dan una
   fuente lineal. Si c_i≥4, contar los campos
   ya exige grado al menos `2c_i+2f_i+s_i`.
3. Sea F_H la suma de f_i sobre los r vértices
   con c_i≥4. Al sumar grados y restar tres por
   propagador (dos campos eliminados y una
   inversa de masa cúbica), resulta
   `D≥2v+3−3r+6m+2F_H+s`. Los v−r vértices
   de c_i=1 sólo pueden aportar hasta v−r
   ternas; por tanto `v+F_H−r≥1+3m`.
   Se obtiene `D≥5+12m−r+s≥5+11m+s`.

## Consecuencia en F13

No hay un nuevo sector neutro de doce F a W13.
El W13 neutro compatible que se había puesto
a cero se puede permitir: entra sólo por su
primer jet. Toda contracción con tres F y un
C se reduce a palabras en los adjuntos, con
factores regulares. El espacio de 351 jets de
[F9](OPUS-B46-SU9-ESTRELLA-F9.md) no restringe la
longitud de las palabras: da siete direcciones
de gradiente cuyas proyecciones pertenecen a
la imagen de J. Se absorben en d7,d8 sin tocar
las ecuaciones espectadoras del testigo:
W6 no ve d7 por su derivada inicial nula, y
W8/W10/W12 sólo ven jets inferiores.
W11 neutro permanece fijado a cero en esta
extensión. Sigue abierta la amplitud física W9.

## Diagnóstico F14 en ese mismo testigo

Con W11=W13 neutros a cero se verificó también la
reparación del gradiente neutro de grado nueve.
W13 compatible se puede volver a permitir: el
cruce de su primer y segundo jet con d1 y d2
es el mismo del certificado F10 para W9, con
los índices de reparación desplazados en cuatro.
El cambio de d2 respecto a la referencia está en
Q·ker J y está cubierto por las siete columnas
mixtas ya verificadas. W9 no ve el nuevo cambio
de d7/d8 a este orden. W11 sigue fijo a cero.

A octavo jet W6 aparecen 18 filas U no nulas.
El W14 líder (directo y pesado) tampoco añade
una fuente dentro del mismo lift. La cota limita
la cuenta a tres F. En el fondo A=−B, con el
polinomio mínimo cúbico ya usado para W12, así
que las palabras más largas siguen reduciéndose
a los mismos 27 repartos. Para los árboles de
tres F, cada vértice tiene un solo C por la
cuenta anterior con m=0. Son cadenas, y los
propagadores y P líderes conservan el tipo.
Los extremos Q se reducen también a las
proyecciones de fondo de W12, tanto las neutras
como las espectadoras, todas nulas.

No se afirma F14: faltan W8⁶, W10⁴ y W12²,
directos y tras la eliminación a esos jets, junto
con la combinación del residuo W6.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f12_slice.py --f14-diagnostic`.

**Continuación:** el [inventario F14](OPUS-B46-SU9-ESTRELLA-F14-CANALES.md)
completa los canales que quedaban y reduce el problema
a las tres ecuaciones W6 del testigo.
