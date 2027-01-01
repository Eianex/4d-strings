**Qué se ha construido:** en 9:0, pares de reglas de orden tres: una que S⁴ rompe y otra que respeta. Nueve conjuntos de 14 a 23 campos son ceros exactos de D y F con S encendido, con un solo quark pesado y el charm hecho por S⁴.
**Qué predicción cambia:** *el charm deja de ser un producto de campos y pasa a valer 1,6 · S⁴ veces el top, 0,004 a 0,03.* Pero **en ninguno de esos conjuntos se juntan las tres fuerzas**: el mejor fallo es 2,5 en 9:0 y 2,0 en 11:0, y hace falta 0,5. En 10:0 no queda ninguno. La regla de N30, la que sí junta las fuerzas, no admite ninguna de las 6561 reglas que harían falta. La idea queda descartada con orden tres, y orden dos es imposible.
**Qué es nuevo y qué es comprobación:** nuevo, que S no puede encenderse con D = 0 en casi ningún par de reglas (1 de cada 680), que S⁴ es siempre par, y los nueve vacíos. Comprobación: que sin tres o cuatro quarks nuevos ligeros las fuerzas fallan. Corrige un punto de mi sección A.

# build-step4: el segundo escalón de las masas como cuarta potencia de S

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18376 a R18389 y R18430 a R18439 (uso R18376 a R18381), solo propuestas. Un autor, sin lector; nivel árbol y un lazo estimado. *La sección A se escribió y se subió antes de calcular (762ac5a9) y no se ha tocado; su corrección está en el apartado 1.*

## Para el propietario

**Paso 1. La idea.** El charm pesa 300 veces menos que el top. Nos falta un número pequeño que lo explique. La cuerda ya trae un campo, S, que necesitamos para otra cosa: esconder las cargas 1/2. Su simetría solo deja usarlo de cuatro en cuatro. Si S vale 0,3, S⁴ vale 0,008. *Es del tamaño bueno.*

**Paso 2. Cómo se fuerza.** Hace falta una regla de cargas que diga: el top sale solo, y los demás tienen que pagar un S⁴. Para eso S⁴ debe llevar carga.

**Paso 3. Lo que no se ve al principio.** Si S⁴ lleva la única carga que hay, lo despierta todo. También da masa a los quarks nuevos y a los neutros ocultos, y esos tienen que seguir ligeros. Así que hacen falta **dos reglas**: una que S⁴ rompe, para las masas, y otra que S⁴ respeta, para proteger.

**Paso 4. S no se enciende gratis.** Un campo encendido empuja sobre las fuerzas. Otros campos tienen que compensar ese empujón, o cuesta energía. Y los que compensan deben respetar las dos reglas. *Casi nunca los hay:*

| En 9:0 | Quedan |
|---|---:|
| reglas que S⁴ respeta, con nueve masas y tres neutrinos ligeros | 457 |
| de ellas, S encuentra quien lo compense | 280 |
| pares con una segunda regla que S⁴ rompe | 1 837 080 |
| de ellos, S encuentra quien lo compense | **2716** |
| un solo quark pesado, solo nuestras fuerzas: conjuntos de campos distintos | 204 |
| nueve masas y tres neutrinos, con todas las cargas | 123 |
| además, un solo quark pesado con todas las cargas | 65 |
| además, cero exacto de D y F con todos encendidos y S también | **9** |
| además, las tres fuerzas se juntan | **0** |

**Paso 5. Lo que sí funciona.** En el mejor de los nueve, con 14 campos y 24 ceros contados:

| dividido por el top | Sale | Medido |
|---|---:|---:|
| charm | 0,015 (0,004 a 0,03) | 0,0035 |
| V_tb, con el Higgs a partes iguales | 0,96 | 1 |
| V_us, con el mismo Higgs | 0,28 | 0,22 |

*El charm sale del tamaño de S⁴ sin empujar ningún campo, aunque unas cuatro veces pesado en la mediana. El mecanismo funciona.* Y no queda ningún campo con color de masa negativa sin pareja, que era el problema de N30.

**Paso 6. Lo que lo mata.** Las fuerzas. Para juntarlas hacen falta tres quarks nuevos ligeros en 9:0, o cuatro en 11:0. Los conjuntos buenos dejan **uno**. El fallo es 3,1 a 3,8. Además la fuerza derecha se rompe a 2 · 10¹¹ GeV, y con eso el neutrino sale de miles de eV.

**Paso 7. El tau sigue mal.** Hay una razón general, sin números. Un solo Higgs ligero no distingue up, down y leptones mientras la fuerza derecha sea exacta. Así que bottom y tau pesan lo mismo que el top, salvo que el d y el leptón de esa familia cambien de sitio. *Ninguna carga lo arregla, tampoco S⁴.* En este conjunto el tau sale a 0,77 del top.

**Paso 8. Qué decisión permite tomar.** S⁴ debe quedarse sin carga, como está en N30. El segundo escalón no es S. Hay que buscarlo en el sitio que sí funciona solo: el cambio de sitio de una familia al romperse la fuerza derecha.

## A. A mano

E = S⁴. v = M_R ÷ M, unos 2 · 10⁻⁵. F lleva Q y L; Fᶜ lleva u, d, e y νᶜ. q es la carga que dejan los campos neutros encendidos, que llevan q = 0. q(E) = s, distinta de 0, de orden tres.

### A1. Con s distinta de 0 ya nada está prohibido para siempre

Un choque de carga −n·s necesita E a la n, con n = 0, 1 o 2. E³ es neutro. El conjugado de E da la carga contraria pero cuesta un lazo: 0,0023 · E, menos que E² si E pasa de 0,0023. Luego hay tres tamaños: **1, E y E².** `symbolic`

### A2. Qué cargas dejan un solo quark pesado

Escribo las cargas respecto a la familia del top: F_i necesita a_i potencias de E y Fᶜ_j necesita b_j, módulo 3. El choque F_i · Fᶜ_j · H sale con E a la (a_i + b_j módulo 3). El top es a = b = 0. Para que no haya otro del tamaño 1, las otras dos familias no pueden cumplir a_i + b_j = 0. Con bottom y tau a primera potencia queda **un solo caso: a = b = 1 en las dos familias ligeras.**

             Fᶜ3   Fᶜ2   Fᶜ1
    F3        1     E     E
    F2        E     E²    E²
    F1        E     E²    E²

*El charm no sale a E: sale a E².* Poner el charm a E pide a + b = 1, es decir (0,1), (1,0) o (2,2). Los dos primeros mezclan la familia 2 con la 3 a tamaño 1. En el tercero F3 · Fᶜ2 sale a E² y V_cb es del orden de uno. `symbolic`

### A3. El Higgs: por qué sin cambio de sitio no hay bottom ni tau ligeros

¿Hace falta q(H) = 0? **Ya no.** El término H · H tiene carga 2 q(H), y E lo arregla siempre. Cuesta como mucho 0,0023 · E², unas 10⁻⁷, y lo que distingue a H_u de H_d* es 0,0023 · v², unas 10⁻¹². Gana la mezcla: el Higgs ligero es mitad y mitad.

Eso es más general que E. Por debajo de la masa de la cuerda y por encima de v la fuerza derecha es exacta. Un Higgs solo, que sea su propio conjugado bajo ella, da **la misma matriz a los up, los down y los leptones**, con SU(4) también exacta. Luego:

    m_b = m_tau = m_top en M_R, si los d y las L ligeras son las de Fᶜ y F

**Ninguna carga cura esto, ni E ni otra.** `symbolic`, salvo correcciones del orden de v y suponiendo que sobrevive un solo Higgs. *Hace falta que el d y la L de la familia del top cambien de sitio, como hizo el d en N30.*

### A4. Con los dos cambios de sitio, la tabla sale casi sola

Sin el d3 quedan las columnas Fᶜ2 y Fᶜ1. Sin la L3, las filas F2 y F1. El d y la L que entran son de (6,1,1) y (1,2,2): su choque con el Higgs lleva un campo que rompe, o sea v. Con E = 0,015:

| dividido por el top | De dónde | Tamaño | Dato en M_R |
|---|---|---:|---:|
| bottom | F3 · Fᶜ2 | E = 0,015 | 0,014 |
| tau | F2 · Fᶜ3 | E = 0,015 | 0,02 |
| strange | F2 · Fᶜ1 | E² = 2 · 10⁻⁴ | 2,8 · 10⁻⁴ |
| mu | F1 · Fᶜ2 | E² = 2 · 10⁻⁴ | 1,2 · 10⁻³ |
| down | primo | v = 2 · 10⁻⁵ | 1,4 · 10⁻⁵ |
| e | primo | v = 2 · 10⁻⁵ | 6 · 10⁻⁶ |
| charm | F2 · Fᶜ2 | E² = 2 · 10⁻⁴ | 3,5 · 10⁻³ |
| up | F1 · Fᶜ1 | E² = 2 · 10⁻⁴ | 6 · 10⁻⁶ |
| V_tb, V_cb | | 1 y E = 0,015 | 1 y 0,04 |

*Seis masas y dos mezclas a un factor 6 o mejor, con dos tamaños: S y v. Fallan charm, 17 veces ligero, y up, 35 veces pesado.* `heuristic`, sin contar números de orden uno. Lo he escrito conociendo los datos: es una comprobación de tamaños, no una predicción.

*Variante.* Si q(H) = −s, el conjugado del Higgs da el cuadrado de abajo a un lazo, sin E: charm y mu a 0,0023, que es lo suyo, pero también strange y up.

### A5. La anomalía

Con a = b = 1, Σ q(F) = 3 q(F3) − 2s = s, y Σ q(Fᶜ) = s. SU(2)_L y SU(2)_R piden lo mismo y quedan iguales solas. SU(4) pide Σ q(S6) = Σ q(H sin pareja). *No choca*, y ya no obliga a que n6 sea múltiplo de 3. El caso de antes, con cargas opuestas, no admitía dos familias iguales y una distinta. `symbolic`, con anomalía universal.

### A6. Lo que puede matarla: con una sola carga de orden tres, E despierta a todos

Por A1, E da masa a todo lo que la regla dejaba ligero:

1. **Quarks nuevos:** M · E o M · E², o sea 10¹⁴ GeV o más. build-point20 vio que sin quarks nuevos ligeros las fuerzas fallan por 4,5 o más.
2. **Neutros n:** masa propia M · E² en vez de M · v². El neutrino mayor sube a

       3 · 10⁻⁵ eV · E² ÷ v² = 15 eV, con v = 2 · 10⁻⁵

3. **El cambio de sitio:** el d3 se une al quark nuevo con M · v, y ese quark tiene ya M · E². Como v es menor que E², *no cambia de sitio*. Entonces b = top.

**Una sola carga de orden tres no sirve.** `heuristic` en los números, `symbolic` en las cargas.

### A7. Lo que hace falta entonces

Dos reglas a la vez: una que E rompe y otra que E respeta. El grupo de cargas G tiene que tener s dentro y, **al quitarle s, dejar todavía una carga de orden tres**: dos de orden tres, o una de orden nueve con s = 3. La que queda protege quarks nuevos y neutros, que pesan entonces con v². Sus masas, con M_R = 10¹³ GeV:

| Lo permite | Masa, GeV |
|---|---:|
| E · v² a nivel árbol | 3 · 10⁶ |
| E² · v² a nivel árbol | 5 · 10⁴ |
| E · v² a un lazo | 7 · 10³ |
| E² · v² a un lazo | 100: **excluido** |

Fuerzas: S entre 0,24 y 0,38 parte SU(8) a unos 10¹⁷ GeV, casi en la cuerda. N30 ya aguantaba 0,3. *No espero que eso mate nada.*

### A8. Precio y premio, y qué mata la idea antes de calcular

- *Se elige:* la cuerda, los campos que se encienden (de ahí sale la regla) y S. v lo ponen las fuerzas.
- *Sale:* bottom, tau, strange, mu, down, e, V_tb y V_cb, en tamaño.
- **Muere si** en las listas de 9:0 ningún conjunto cumple a la vez: (i) s distinta de 0; (ii) una carga que E respeta y protege n y quarks nuevos; (iii) un solo up sin E; (iv) las demás familias con E. Las condiciones (i) y (ii) solas son una pregunta sobre el grupo G, y se miran las primeras.

## 1. Corrección a la sección A

- **A2 decía que solo valía a = b = 1 en las dos familias ligeras.** Es cierto si las tres familias llevan la misma carga en la otra regla, la que S⁴ respeta. Si una lleva carga distinta, no se mezcla y valen más casos, con charm a E y up a E². Por eso la cuenta final no pide ningún dibujo de familias: mira las tres masas.
- El caso a = b = 1 existe: 11 151 de 428 985 pares, 1 de cada 38. Por azar tocaría 1 de cada 36. *La cuerda ni lo busca ni lo evita.* Pero en ninguno de ellos encuentra S quien lo compense. `numerical`
- **A8 decía que bastaba con mirar si existen las dos reglas.** Existen de sobra. Lo que corta es D = 0 para S, que no había previsto.

## 2. Las reglas

- Los estados de 9:0, quitando las fuerzas que guardamos, llevan 10 cargas independientes de orden tres: 29 524 reglas. Hay 124 campos neutros y 5 que rompen: 11, 37, 101, 451 y 655. `numerical`, lista completa.
- **Orden dos es imposible.** Hay 12 cargas independientes de orden dos y S⁴ es par en todas. `numerical`, lista completa en 9:0. Una regla de orden cuatro con S⁴ de carga 2 no está mirada.
- *Pares.* Regla B, que S⁴ respeta: nueve masas, un campo que rompe con carga y tres neutros de sobra. Regla A, cualquiera que S⁴ rompe. Dos A que difieren en B son la misma.

## 3. S en equilibrio

Busco pesos positivos u de los campos neutros con Σ u · carga = − (carga de S⁴). Sin eso, D no es cero con S encendido.

| | reglas B | con S compensado | pares | con S compensado | conjuntos finales |
|---|---:|---:|---:|---:|---:|
| 9:0 | 457 | 280 | 1 837 080 | 2716 | 204 → 123 |
| 10:0 | 351 | 230 | 1 509 030 | 1840 | 288 → **0** |
| 11:0 | 538 | 360 | 2 361 960 | 1612 | 304 → 176 |

La última columna es: solo nuestras fuerzas y un up pesado → además nueve masas y tres neutrinos, con las etiquetas derechas incluidas. `numerical`, lista completa para reglas de orden tres.

- *Control:* el mismo programa dice que S sí se compensa en N30 y con los 124 campos.
- **La regla de N30** (y de N32, es la misma) deja 37 campos neutros. Con ella, S se compensa en 0 de 6561 reglas A. `numerical`, completo. *Las fuerzas de 9:0 viven en esa regla; el segundo escalón por S⁴, fuera de ella.*

## 4. Las fuerzas

Con todos los campos a 0,45 y S de 0,35 o 0,1, el menor de los dos fallos. n6 es el número de (6,1,1) que quedan ligeros cuando S⁴ cuenta como neutro.

| n6 | 9:0: conjuntos y mejor fallo | 11:0: conjuntos y mejor fallo |
|---|---|---|
| 1 | 90 · 2,78 | 32 · 2,01 |
| 2 | 6 · 4,98 | 21 · 4,91 |
| 3 | 18 · 4,24 | 98 · 3,79 |
| 4 | 15 · 2,47 | no hay |

- En 9:0 están los 129 con nueve masas. En 11:0, 151 de 200; de los otros 49 he mirado 31, solo con S = 0,35, y dan 4,9 o más. Para 11:0 no tengo las masas de sus escalares: están sin contar. `numerical` sobre una estimación a un lazo.
- Cambiar el tamaño de los campos, de 0,3 a 0,8, mueve el mejor de 11:0 entre 2,5 y 3,0.
- **S grande no es lo que mata.** Con S = 0,1 en vez de 0,35 los fallos cambian en 0,9 o menos en los nueve conjuntos mirados.
- Los 15 de n6 = 4 con fallo 2,47 no son un candidato: no protegen los tres neutrinos. Con neutrinos, el mejor es 2,78.

## 5. Los nueve vacíos

D = F = 0 con todos encendidos y S también, V ÷ g² de 2 · 10⁻¹⁸ a 2 · 10⁻¹⁶ en doble precisión. *No lo afirmo como vacío exacto: es el mismo control que en N30.* Cinco tienen 14 campos, uno 21 y tres 23. Muchos son copias bajo los grupos ocultos. Cuatro intentos por conjunto: los otros 56 no quedan demostrados sin cero.

- Con 11, 451 y 655 encendidos protegen los tres neutrinos. Ningún escalar de color de masa negativa se queda sin pareja.
- Por cargas cambia de sitio un solo d, como pedía A4.

**El primero** (52, 103, 106, 464, 550, 565, 566, 579, 589, 602, 646, 686, 695, 697; Higgs 196 y 170), 24 ceros, tamaño común 0,35, S de 0,21 a 0,40, cuatro juegos de números de orden uno:

| dividido por el top | Higgs solo H_u | a partes iguales | Medido en M_R |
|---|---:|---:|---:|
| charm | 0,015 | 0,015 | 0,0035 |
| up | 8 · 10⁻⁸ | 3 · 10⁻⁸ | 6 · 10⁻⁶ |
| bottom | 4 · 10⁻⁴ | 0,28 | 0,014 |
| strange | 6 · 10⁻⁷ | 0,0025 | 2,8 · 10⁻⁴ |
| down | 2 · 10⁻¹⁰ | 2 · 10⁻¹⁴ | 1,4 · 10⁻⁵ |
| tau | 3 · 10⁻⁶ | 0,77 | 0,02 |
| mu | 6 · 10⁻⁸ | 0,007 | 1,2 · 10⁻³ |
| V_tb, V_us, V_cb | 0,39 · 0,33 · 0,38 | 0,96 · 0,28 · 0,0025 | 1 · 0,22 · 0,04 |
| ν₃, ν₂, eV | 5000 · 340 | 2500 · 170 | 0,05 · 0,009 |

- charm ÷ (top · S⁴) = 1,6 (de 1,0 a 3,4). `numerical` De cero a cero el charm crece como S⁴ elevado a 0,6, porque los demás campos también cambian.
- Fallo de las fuerzas 3,1 a 3,8. M_R = 2 · 10¹¹ GeV. Los quarks nuevos pesan unos 10¹⁰ GeV o más. La primera familia sale sin masa en la práctica.
- El segundo y el tercer tipo (21 y 23 campos) dan fallo de 6 a 7,5.

## 6. Por qué el tau no lo cura ninguna carga

1. Entre la masa de la cuerda y M_R la fuerza derecha y SU(4) son exactas.
2. El Higgs (1,2,2) complejo son dos dobletes. Si quedan dos ligeros, tenemos dos Higgs. Si queda uno, es la mitad real: Φ igual a su conjugado.
3. Con Φ real, F · Fᶜ · Φ da la misma matriz a up, down y leptones.
4. Luego m_b = m_tau = m_top en M_R, salvo términos del orden de v o un cambio de sitio del d y de la L.

`symbolic` los puntos 1, 3 y 4. El punto 2 supone que H_u y H_d* se mezclan más de lo que los separa v (build-n30, R18373). *Contradice una frase habitual: que el bottom y el tau ligeros se explican con una carga.* En estos modelos, no.

**N30, una línea:** no, la L de la familia del top no se mueve como el d; sigue ligera en los 24 ceros mirados en build-n30 y en los de charm bajado.

## 7. Qué se elige y qué sale

Se eligen la cuerda, los 14 campos, su tamaño común y S. Sale el tamaño del charm y que hay un top. Fallan las fuerzas, los neutrinos, el tau, el bottom y la primera familia. *Una acertada contra cinco fallos: no es un candidato.*

## 8. Límites

- La compensación de S exige campos neutros bajo las dos reglas. Si compensara un campo con carga A, la regla A se rompería a primera potencia y no en S⁴.
- No hay término de un lazo en D. Si existiera una fuerza con anomalía, su empujón podría compensar a S. No lo he mirado.
- Las reglas son de orden tres. Quedan sin mirar orden cuatro, nueve y mayores.
- Fuerzas a un lazo estimado; el umbral de 0,5 es el de las pasadas anteriores.

## 9. Títulos propuestos

- **R18376** (`symbolic`): con una sola regla de orden tres rota por S⁴, los quarks nuevos y los neutros protegidos pesan M · S⁸ o más; hacen falta dos reglas.
- **R18377** (`numerical`): en 9:0, 2716 de 1 837 080 pares de reglas de orden tres dejan S encendido con D = 0; en 10:0, 1840 de 1 509 030, y ninguno da nueve masas; en 11:0, 1612 de 2 361 960.
- **R18378** (`numerical`): la regla de N30 no admite ninguna segunda regla de orden tres rota por S⁴ con S en equilibrio (0 de 6561).
- **R18379** (`numerical`): hay nueve conjuntos de 9:0 con D = F = 0, S encendido, S⁴ con carga y un solo quark pesado; en el de 14 campos, charm = 1,6 · S⁴ · top.
- **R18380** (`numerical`): en los conjuntos con S⁴ cargado las fuerzas fallan por 2,5 o más en 9:0.
- **R18381** (`symbolic`, apoyado en R18373): con un solo Higgs ligero y la fuerza derecha exacta hasta M_R, m_b = m_tau = m_top en M_R si no hay cambio de sitio.

**Líneas para el mapa.** S⁴ como segundo escalón · cerrado en orden tres · el charm sale, las fuerzas no. 9:0, 14 campos · en reserva · vacío limpio sin color negativo; fuerzas 3,1.

## 10. Siguiente paso exacto

El tau y el bottom piden un cambio de sitio, y en N30 el d ya lo hace solo. Queda la pregunta con la que cerré build-n30, y ahora es la única puerta:

1. En la regla de N30, listar los dobletes (1,2,2) espejo que quedan sin pareja pesada, y cuánto los atan la L 69, la L 95 y sus primos, con dos campos que rompen. Es la orden `swap` escrita para L.
2. Probar los cinco campos que rompen, no solo 11 y 451: el 37, el 101 y el 655 también están y cambian esas uniones.
3. Si la L del top cambia de sitio con alguno, repetir `run`. **Si no, N30 cae por R18381 y hay que pedir el cambio de sitio de d y L como primera condición del filtro.**

Programa: [build_step4.py](../scripts/build_step4.py). Datos: [build_step4.txt](../data/build_step4.txt).
