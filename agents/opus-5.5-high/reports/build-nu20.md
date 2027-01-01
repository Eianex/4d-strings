> **Nota del 1 de enero de 2027, de build-nine y build-point20.** La frase «en la lista de D20 ningún punto da un neutrino mayor por debajo de 1000 eV» vale solo para *el punto calculado de cada clase*. build-point20 ha encontrado en 10:0 el punto P28, con D = F = 0, fallo 0,5 a 0,6 y neutrino mayor de 20 a 30 eV. D20 de orden tres no está cerrada. Además, aquí no se miró F = 0: el punto de 35 campos de D20 no es un vacío (build-pot20). El «punto de 35 campos» de 9:0 del apartado 5 sí tiene D = F = 0.

**Qué se ha construido:** la matriz completa de los neutrinos de D20 con los choques que la cuerda hereda de verdad, y la cuenta de fuerzas con S encendido en un punto con D = 0 en todas las direcciones.
**Qué predicción cambia:** *D20 no da los dos neutrinos en ningún punto de mi lista.* Donde las fuerzas cierran (fallo 0,02 a 0,48), el neutrino mayor pesa más de 1000 eV. Donde pesa poco, el fallo es 0,8 o más. La cuerda gemela 9:0 queda más cerca: neutrino mayor de 0,1 a 10 eV con fallo 0,7 a 1.
**Qué es nuevo y qué es comprobación:** nuevo, la regla que lo decide: *el neutrino derecho del top necesita una pareja que no pueda pesar sola*. Nuevo también, que en 9:0 la masa del neutrino no depende de S ni de M_R. Comprobación: las masas de build-loop20. **Mis números de build-end8 estaban mal: ver el paso 2.**

# build-nu20: el segundo neutrino de D20

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026 y 1 de enero de 2027. IDs R18226 a R18229 y R18280 a R18289, solo propuestas. Un autor, sin lector; nivel árbol y un lazo. *La sección A se escribió y se subió antes de calcular (fc6baae8) y no se ha tocado; A5 se añadió después.*

## Para el propietario

**Paso 1. Qué buscábamos.** Los neutrinos tienen masas pequeñas: una de al menos 0,05 eV y otra de al menos 0,009 eV. En el pase anterior D20 daba la primera pero no la segunda. Quería encontrar qué frenaba a la segunda.

**Paso 2. Una corrección mía.** Un campo encendido puede dar masa a dos partículas. Yo dejaba que su campo conjugado hiciera lo mismo. *En esta cuerda no puede*, salvo con una corrección cuántica unas 400 veces menor. Lo encontró otra línea, build-loop20. Al rehacer mis cuentas cambia esto:

| Número de build-end8 | Antes | Ahora |
|---|---:|---:|
| fallo de mi punto, S = 0,01 | 0,54 | 0,87 |
| su neutrino mayor | dentro de 0,05 eV | varios eV (calculado en el punto de 48 campos del que sale) |
| punto con S grande | 0,44 | 0,11 a 0,28, pero con neutrinos absurdos |
| masa de las medias cargas | S · x³ | igual |
| final de la fuerza oculta, Sp(8) | sin nada ligero | igual |

*Lo bueno del pase anterior aguanta: S sigue quitando la duda del final de SU(8). El neutrino, no.*

**Paso 3. Cómo se hace ligero un neutrino.** El neutrino derecho es pesado. Cuanto más pesa, más ligero es el izquierdo:

    masa ligera = (masa parecida a la del top)² ÷ masa del derecho

Con 120 GeV arriba, para llegar a 0,05 eV hace falta un derecho de 3 · 10¹⁴ GeV.

**Paso 4. Por qué falla D20.** El neutrino derecho siente la fuerza derecha, así que solo pesa si esa fuerza se rompe, a la energía M_R. Además tiene que juntarse con una partícula neutra oculta. Hay dos casos:

1. *La pareja ya pesa por su cuenta*, tanto como la cuerda. Entonces al derecho le toca M_R² ÷ M. Con M_R = 3 · 10¹³ GeV son 2 · 10⁹ GeV. El izquierdo sale a 8000 eV.
2. *La pareja no puede pesar sola*, porque una carga lo prohíbe. Entonces los dos forman un estado de masa M_R y el izquierdo queda muy ligero.

Solo sirve el caso 2. En el mejor punto para las fuerzas ocurre el caso 1, y peor: esa unión solo llega con la corrección pequeña. *El neutrino sale a más de un millón de eV.* Los experimentos dicen menos de 1 eV.

**Paso 5. He mirado la lista entera.** Son 2003 puntos de la lista que ya existía. Los he agrupado en 241 clases y he calculado un punto de cada una.

| Filtro | Quedan |
|---|---:|
| clases | 241 |
| fuerzas con fallo menor que 0,6 | 11 |
| y con un quark top | 9 |
| y con neutrino mayor por debajo de 1000 eV | **0** |

*D20 no muere del todo, porque la lista solo cubre reglas de orden tres. Pero en esta lista no hay ningún punto bueno.*

**Paso 6. La gemela 9:0.** Es la misma cuerda con otra forma de dividirla. También tiene su campo S. En un punto con 28 campos y D = 0 en todas las direcciones, la pareja está protegida: caso 2. Ahí sale algo bonito: *la masa del neutrino no cambia si muevo S ni M_R*. Solo depende de la masa del top, de la masa de la cuerda y del tamaño de la corrección cuántica:

    m = (masa del top)² ÷ M ÷ (0,0023)²  ≈  5 eV

El cálculo completo da de 0,1 a 10 eV. El dato es 0,05. El segundo sale entre 0,00001 y 0,0001 eV y debería tener 0,009. Las fuerzas fallan por 0,7 a 1. *Está cerca en las tres cosas y no acierta en ninguna.*

**Paso 7. Qué decisión permite tomar.** Dejar de buscar puntos de D20 solo por las fuerzas. La primera pregunta a un punto debe ser si la pareja del neutrino derecho está protegida. *Es una cuenta de cargas de un cuarto de segundo, y ahorra todo lo demás.*

## 1. Los choques, contados

`build_nu20.py`; salidas en `data/build_nu20.txt`.

Una masa vale M · xⁿ · (M_R/M)ᵇ · S^(4k) · (0,0023)ᵉ.

- *Árbol (e = 0):* campos de una sola mano, con n + b + 4k − 1 cambios de etiqueta derecha. Están contados plano a plano hasta cuatro cambios. Por encima uso la red de etiquetas y el signo por plano. n llega hasta 5.
- *Compañeros de fuerzas separadas:* se unen a la materia con un solo conjugado.
- *Un lazo (e = 1):* cualquier campo; n contado hasta 3, y por encima cargas exactas con n = 5. El factor 0,0023 es una estimación (`heuristic`).
- *El exponente de x con S⁴, que en build-end8 supuse 2, sale de 3 a 5* en los choques de neutrinos del punto de 42. `numerical`
- Los antiochos pesan S · x³ en D20 con campos de una mano, igual que antes. En 9:0 pesan S · x en los puntos de 28, 30, 45, 50 y 54 campos, y S · x⁴ en el de 35. `numerical`

## 2. Las cuatro puertas de A2

- **(a) Higgs mezcla de 246 y 254.** Comprobado: segundo quark 0,0 en todos los casos. Sigue habiendo un solo quark pesado, y los neutrinos apenas cambian. *Cerrada.* `numerical`
- **(b) Conjugados.** Dan masa a la segunda fila, pero también a las parejas que había que proteger. *Hacen más daño que bien.*
- **(c) L de más.** Están en la matriz. No cambian el resultado.
- **(d) S².** Prohibido por el centro de SU(8). *Cerrada.* `symbolic`

Higgs usados, para build-fam20: los campos **246 y 254** y su mezcla a partes iguales. En 9:0, 246 y 526, y a veces 170 y 196.

## 3. El punto de las fuerzas, 35 campos

Es la parte del punto de 42 de build-loop20 sin parejas que se diferencien en una raíz. D = 0 en todas las direcciones. Fuerzas: las nuestras y Sp(8). `numerical`

- Rejilla de 30 parejas (x, S). El fallo es menor que 0,5 en **las 30**: de 0,02 a 0,36, con M_R de 6 · 10¹² a 1,7 · 10¹⁴ GeV.
- S puede valer de 0,001 a 0,1. *El tamaño de S ya no decide nada aquí.*
- Neutrino mayor: de 6 · 10⁵ a 2 · 10¹⁰ eV. **Aprueban 0 de 30.** Por encima de 10⁶ eV la fórmula deja de ser exacta, pero el punto está muerto igual.
- Causa: de 131 neutros, 124 se emparejan sin campos que rompan. De los otros 7, cuatro se unen con uno que rompe *y un lazo*, y tres necesitan dos.
- El suelo sin contar lazos es m_top² · M/M_R²: de 300 a 2 · 10⁵ eV en esa rejilla. *Cambiar el factor 0,0023 no lo salva.* `heuristic`

## 4. La lista entera

- `protected`: 2003 puntos de los 53 tipos con cota de fuerzas menor que 2. Cargas exactas: cuántos neutros quedan sin masa con los campos grandes, con S⁴ y con un campo que rompe. Salen 177 clases, 241 contando el número de campos.
- `quick`: fuerzas de un punto de cada una, con x = 0,3 y 0,6 y S = 0,003 y 0,01. Once bajan de 0,6.

| Campos | Mejor fallo | Neutrino mayor, eV | Muere por |
|---:|---:|---:|---|
| 39 y 42 | 0,02 | 10⁶ a 10⁹ | pareja con masa propia |
| 44 | 0,11 | más de 10⁸ | lo mismo |
| 46 | 0,16 | 10⁶ a 10¹⁰ | protegida otra pareja, no la del top |
| 43 y 40 | 0,43 | 10⁵ a 10⁹ | lo mismo |
| 40 | 0,48 | 2000 a 10⁵ | pareja con masa propia |
| 38 | 0,53 | 10⁸ a 10⁹ | lo mismo |
| 40, otra clase del mismo tipo que 38 | 0,53 | 10⁹ | lo mismo |
| 27 y 30 | 0,19 | — | pierden el top |

- Con neutrino mayor de 1 a 40 eV quedan el de 46 de build-loop20 (fallo 0,84 a 0,92) y el de 48 (0,88). Los dos tienen la pareja protegida hasta S⁴.

## 5. 9:0

S existe: campos 61, 64, 72 y 81, sin girar ni dividir, mano +1. Su masa a un lazo es positiva (build-loop20). `numerical`

| Campos | Fallo | Neutrino mayor, eV | Segundo, eV |
|---:|---:|---:|---:|
| 45, 35 y 30 | 0,03 a 0,32 | 4000 a 10⁹ | hasta 1 |
| 28, D = 0 en todas las direcciones | 0,77 a 1,00 | 0,06 a 30 | 5 · 10⁻⁹ a 4 · 10⁻⁵ |
| 54, con 39 parejas de D sin comprobar | 0,66 a 1,00 | 0,1 a 12 | 4 · 10⁻⁷ a 4 · 10⁻⁴ |
| 50 | 0,45 a 1,08 | 9000 a 10⁷ | hasta 10⁻³ |

En el de 54, con seis juegos de números, el neutrino mayor es el mismo para S = 0,001 y 0,01 y para M_R de 1,3 a 2,3 · 10¹³ GeV. *La masa propia de la pareja lleva M_R² y se cancela.* La lectura m_top²/(M · 0,0023²) es `heuristic`. **Con un solo lazo en vez de dos saldría 0,013 eV.** Aprueban 0 de las 12 parejas (x, S) del punto de 54, y ninguna de los otros cinco puntos.

## 6. El tamaño de S

- La masa a un lazo de S es positiva en las dos cuerdas. Hace falta que los campos vecinos, o un término D, la vuelvan negativa. `numerical` en build-loop20.
- Con masas de un lazo y un freno |S|⁸, el tamaño natural es 0,3 a 0,5. El 0,01 de build-end8 pedía cancelar una parte en 10¹⁰. `heuristic`
- *Buena noticia:* en el punto de 35 las fuerzas aceptan S = 0,1. **S ya no tiene que ser pequeño por las fuerzas.**

## 7. Límites

- Solo reglas de orden tres, y un punto por clase. Otro punto de la misma clase puede dar otro neutrino.
- Los neutrinos llevan de 3 a 6 juegos de números de orden uno. Las medianas valen en un factor 10.
- Fuerzas a un lazo, con los escalares en las masas de build-loop20 y sin umbrales de la cuerda. Un cambio de 0,2 a 0,5 en el fallo es posible. *Por eso 9:0 con 0,7 no está cerrada.*
- He supuesto que el factor de un lazo vale también para masas sin ningún campo encendido, si las etiquetas lo permiten.
- Los antiochos no son materia heredada. Su choque cumple la regla de una mano, pero no he calculado su número.
- *Frase de la lista de 32 que rompe:* la supersimetría del espacio y el tiempo.
- Máquina: unos 100 minutos, algo más de lo previsto.

## 8. Títulos propuestos para el registro

- **R18226** (`numerical`): corrige R18223 y R18224. Con choques de una mano, el punto de 31 campos falla por 0,83 o más y el neutrino mayor no sale en 0,05 eV.
- **R18227** (`symbolic` + `numerical`): los dos Higgs que dan top en D20 usan el mismo u. Su mezcla deja un solo quark pesado y no crea un segundo neutrino.
- **R18228** (`numerical`): en las 241 clases de la lista de orden tres de D20, ninguna tiene a la vez fuerzas con fallo menor que 0,6, top y neutrino mayor por debajo de 1000 eV (un punto por clase).
- **R18229** (`heuristic`): el neutrino derecho del top necesita una pareja sin masa propia; si no, m ≥ m_top² · M/M_R².
- **R18280** (`numerical`): en 9:0 hay puntos con esa pareja protegida: neutrino mayor de 0,1 a 10 eV, sin depender de S ni de M_R, con fallo 0,7 a 1.

**Líneas para el mapa.** D20, punto de 42 o 35 · muerto · neutrino de más de 10⁵ eV. D20, orden tres · casi cerrada · fuerzas y neutrinos se excluyen. 9:0, punto de 28 · viva, justa · neutrinos de eV, fallo 0,77.

## 9. Siguiente paso exacto

Pasar la cuenta de cargas (`protected`) a la lista de 9:0, que ya existe. Quedarse con los puntos donde la pareja del neutrino derecho del top se une a él *a nivel árbol o con un solo lazo*, y calcular solo ahí las fuerzas. La cuenta a mano da 0,013 eV en ese caso.

## A. A mano, antes de calcular

### A0. Hay que rehacer el punto

build-loop20 ha encontrado un error en las masas de build-nolock. Yo lo heredé en build-end8. A nivel árbol, un campo da masa a dos fermiones de materia, pero *su conjugado no*. Con la regla buena el punto de 48 campos falla por 1,8 o más. **Mi punto de 31 campos es una parte de ese, así que queda en suspenso.** Trabajo ahora con el de 42 campos (fallo 0,41 sin S), con las masas prohibidas a un lazo: factor g²/16π² = 0,0023.

### A1. La matriz de los neutros

En el orden (ν, νᶜ, n), con n los neutros ocultos:

          ν     νᶜ     n
    ν     0     D      D'
    νᶜ    Dᵀ    v²..   v..
    n     D'ᵀ   v..    1, S⁴, lazo..

Aquí v = M_R/M. Los ligeros son m = − (D, D') · N⁻¹ · (D, D')ᵀ.

- **Por qué pesa uno.** Q u H y L νᶜ H son el mismo choque, porque SU(4) une Q con L y u con νᶜ. Un solo quark pesado quiere decir D de rango 1. *A primer orden solo un ν se entera del Higgs.* `symbolic`
- **Qué hace falta para el segundo.** Otra fila de D o D', con más campos encendidos: tamaño y₂. Entonces m₂ ≈ (y₂ · 174 GeV)² × μ₂ ÷ M_R². Con M_R = 3 · 10¹³ GeV y μ₂ hasta M, 0,009 eV pide y₂ ≥ 2 · 10⁻⁵ o más. *No pide mucho.* Lo que lo impide debe ser una carga, no un tamaño.

### A2. Las cuatro puertas

- **(a) Higgs mezcla de los dos que dan top (246 y 254).** Los dos choques son Q(387) u(403) H y Q(349) u(403) H. *El mismo u.* La suma sigue teniendo una sola columna: rango 1. **Queda un solo quark pesado, y tampoco nace el segundo neutrino.** Puerta cerrada, a primer orden. `symbolic`
- **(b) Campos conjugados.** A nivel árbol no valen entre materia. Un neutro que es compañero de una fuerza separada se une a la materia con un conjugado, una vez. A un lazo valen todos, con 0,0023. *Es la puerta más abierta.*
- **(c) Las L de más.** Mezclan las tres ν ligeras, pero no cambian el número de filas de D. Pueden repartir, no crear.
- **(d) S² en vez de S⁴.** S tiene dos índices de SU(8). El centro de SU(8) cuenta índices módulo 8: S² tiene 4 y S⁴ tiene 8. *Con materia neutra bajo SU(8) solo vale S⁴.* El 4 es 8 ÷ 2 y no se elige. S por su conjugado siempre vale, pero no lleva carga: no abre nada. `symbolic`

### A3. Qué cuenta como aprobado

Se fija ahora. En la **misma** pareja (x, S):

1. fallo de las fuerzas menor que 0,5 y ninguna pareja visible por debajo de 1 TeV;
2. masa mayor entre 0,01 y 0,25 eV;
3. segunda entre 0,0009 y 0,09 eV;
4. en la mediana de varios juegos de números de orden uno, con el Higgs que da el top mayor que 0,3.

Rejilla: x = 0,17; 0,3; 0,45; 0,6; 0,8; 1. S = 0,001; 0,003; 0,01; 0,03; 0,1. Son 30 parejas por punto. *Lo contaré entero.* El exponente de x en los términos con S⁴ se contará con las cargas y las etiquetas derechas, no se supone.

### A4. ¿Es natural S = 0,01?

El potencial de S es m²|S|² + (acoplamiento) |S|ᵏ/M^(k−4). La masa de build-loop20 es m² = +0,034 g² M_s², **positiva**. En el punto vacío, el lazo apaga S. Con D = 0 por J y k = 8 (S⁴ al cuadrado), un valor S = 0,01 M pediría m² ≈ −S⁶ = −10⁻¹² M². *Con masas de un lazo de 10⁻² M², la escala natural de S es otra: con k = 4 sale 0,1 a 1, y con k = 8, cerca de 0,5.* Un S pequeño pide que las masas de los campos vecinos cancelen esa de S con mucha precisión, o un término D. Hay que decirlo así: **0,01 no es natural.** `heuristic`

### A5. La mano de S (añadido a petición de build-copy23; para build-pot20)

**S nace en el sector sin girar ni dividir, (0, 0, 0). Su mano es visible y vale +1**, igual que la de los campos grandes y la de los que rompen: todos tienen suma de etiquetas derechas +6. No hay mano oculta que corregir, y D = 0 vale como está hecho. Los únicos 128 escalares sin mano de D20 son los (2_L; 8̄), del sector de la división, y aquí están apagados. `numerical`
