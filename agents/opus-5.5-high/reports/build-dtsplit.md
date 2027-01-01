# build-dtsplit: ¿pesa un lazo el triplete y deja ligero el Higgs?

**Qué se ha construido:** las masas a un lazo de los dos escalares con color obligados y del Higgs, en las 75 cuerdas donde las familias son planos, y el mismo escalar en la cuerda 73, de orden doce.
**Qué cambia:** el triplete queda siempre *por encima* del Higgs, y siempre por la misma cantidad. En la cuerda 12 pesa 2·10¹⁶ GeV y el protón dura unos 10³⁷ años: no se ve. Pero la 12 cae por otro sitio: otro escalar con color, no este, encabeza la caída.
**Nuevo y comprobación:** nuevo, la separación por planos, la diferencia fija de 12 unidades y el triplete de la 73. Comprobación: la regla de recuento contra la integral exacta en tres cuerdas.

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18591 a R18599 y R18610 a R18612, solo propuestas. Un autor, sin lector. La sección A, escrita antes de calcular, queda al final sin tocar.

## Para el propietario, por pasos

**Paso 1. El problema viejo.** El Higgs tiene un hermano con color, el triplete T. El Higgs debe ser ligero. T debe ser muy pesado, porque deshace el protón. En las teorías de unificación, separarlos cuesta mucho.

**Paso 2. Aquí los separan los planos.** Los dos son partes de un mismo grupo de cinco campos. Cada plano oculto deja pasar solo una parte:

- plano 1: el triplete T₁;
- plano 2: el triplete T₂;
- plano 3: el Higgs.

Nunca salen los dos en el mismo plano. Aun así, a primer orden los tres son ligeros.

**Paso 3. Las vibraciones del vacío les dan masa.** Las fuerzas y los escalares suben la masa al cuadrado. Los fermiones la bajan. Cuento en unidades de g² M_s² ÷ 48π².

**Paso 4. El triplete gana siempre, y por lo mismo.** En las 75 cuerdas, m²(T) − m²(Higgs) = 12. Sale de tres partes:

- 2, porque el color es una fuerza mayor que la débil;
- 2, porque el Higgs une una pareja de fermiones más;
- 8, de los escalares que aparecen al quitar las supercompañeras.

*El top no los separa:* los dos unen seis parejas de quarks y leptones de las familias.

**Paso 5. Tres clases de cuerda.**

| clase | Higgs | triplete | cuerdas |
|---|---|---|---:|
| A | −12 | 0 | 12 |
| B | −20 | −8 | 27 |
| C | +12 | +24 | 36 |

Negativo quiere decir que el campo se enciende solo. Solo la A hace lo buscado: Higgs encendido y triplete sin encender. En la B se rompe también el color. En la C el lazo no enciende el Higgs.

**Paso 6. El cero había que afinarlo.** En la clase A la regla da cero para el triplete. La integral exacta de la cuerda 12 da un número pequeño y positivo: +0,0033 g² M_s². Son unos 2·10¹⁶ GeV.

**Paso 7. El protón.** Con esa masa dura unos 10³⁷ años en el canal kaón + antileptón. El límite medido es 3,6·10³³. Sobra un factor de unos tres mil: *no lo rompe, y tampoco se puede ver.*

**Paso 8. Lo que falla.** Hay otros tres escalares con color, que no son estos dos, con masa negativa. Entre los grupos de campos que pueden crecer sin coste, el de menor masa media lleva color. El mejor grupo neutro queda detrás: −8 contra −12. *En la clase A, lo primero que se rompe no es la fuerza débil, sino el color.* Además, el Higgs sale con 6·10¹⁶ GeV de masa negativa, no con 100 GeV: la separación ayuda al protón, no explica por qué el Higgs es ligero.

**Paso 9. La cuerda 73.** También tiene el triplete obligado, y uno solo es peligroso. Une las familias 1 y 2, que ahí son las ligeras. El top no protege al protón.

**Qué decisión permite.** La separación triplete–Higgs deja de ser motivo para descartar cuerdas de la clase A. El motivo es el otro escalar con color. Para la 73 hay que calcular la masa de un solo campo, T₃.

## 1. La ley de la diferencia

**Separación por planos.** `symbolic` (A1 y A2): las familias Q, u, e salen de dos dieces; los tres escalares, de un solo cinco. Cierra R18584: T se acopla a u e en las 75, no solo en tres.

**Recuento.** m² = S + (3/2) C − 2F. Columnas: lo que es igual en las 75.

| parte | H₃ | T | T − H |
|---|---:|---:|---:|
| fuerzas, C | 3 | 4 | +3/2 |
| escalares del mismo grupo | 1/2 | 1 | +1/2 |
| parejas de los dieces | 6 | 6 | 0 |
| parejas de un cinco de fermiones y un neutro | 3 | 2 | +2 |
| productos de tres escalares | 12 | 12 | 0 |
| traza de cargas | igual | igual | 0 |
| escalares impares | x | x + 8 | +8 |
| **total** | | | **+12** |

`numerical`, las 75 cuerdas. Con una pareja de fermiones pasa lo contrario que con los escalares: en el plano 3 vive el triplete ~d₃, y en los planos 1 y 2, el doblete ~L. H₃ se une al primero, con tres colores; T, al segundo, con dos.

*El 8 lo he contado, no demostrado.* Sale igual con 32, 48 y 72 parejas de escalares impares, así que debe tener una razón. No la tengo.

## 2. Masas exactas

Integral de build-loop20 con el adaptador de build-onetest. Unidades de g² M_s². `numerical`

| cuerda | campo | regla | exacto |
|---|---|---:|---:|
| 12 (A) | H₃ | −0,0253 | **−0,0253** |
| 12 (A) | T₁ = T₂ | 0 | **+0,0033** |
| 12 (A) | otro con color, 109 | −0,0127 | −0,0144 |
| 11 (B) | H₃ | −0,0422 | −0,0400 |
| 11 (B) | T₁ | −0,0169 | −0,0158 |
| 31 (C) | H₃ | +0,0253 | +0,0320 |
| 31 (C) | T₁ | +0,0507 | +0,0473 |

La diferencia exacta es 0,029, 0,024 y 0,015; la regla da 0,0253. *El orden T > H se mantiene; la igualdad exacta de las 75 es de la regla, no de la integral.*

**Precisión.** La función de partición de la 12 es invariante modular en las diez cifras impresas. El error de la red en z cae como 1/n²; los valores están extrapolados con n = 12 y 16 en H₃ y T₁ de la 12, y con 8 y 12 en los demás. El corte en τ₂ (2,3 o 2,8) mueve T₁ en 0,0003. T₁ = +0,0033 ± 0,0004.

**Un aviso para quien use el programa.** Con el corte en τ₂ = 4 sale −0,025 para T₁. Es falso: el término de contacto es una diferencia segunda de números enormes y el redondeo lo destruye por encima de τ₂ ≈ 3,5 (pasa de 1622 a 57 834 al reducir el paso). Hay que cortar en 3 o menos.

**¿Mezcla de T con compañeros de otros cajones?** En el vacío no la hay: P y R distintas. Con campos encendidos puede haberla; no calculada.

**Otros escalares con color del cajón 0 en la 12** (regla): tres multipletes a −6 y uno de color y débil, de tres, a +18. En el cajón 2, dos a −12 y once entre +24 y +48.

## 3. Quién cae primero

Busco el grupo de escalares ordinarios con carga total cero, sin dos miembros unidos por una fuerza ni por un producto de tres, con menor masa media. Programa entero, óptimo demostrado. Unidades de la regla. `numerical`

| grupo de la cuerda 12 | media |
|---|---:|
| el mejor de todos: 109 (color), uno de color y débil, cinco neutros, uno débil | **−12** |
| el mejor sin color | −8 |
| el mejor solo de neutros | −8 |

*Los tripletes T no están en el primero.* Lo mismo, con los mismos tres números, en las otras once cuerdas de la clase A.

Límites: F = 0 exigido producto a producto, sin cancelaciones y solo con productos de tres; los de más campos pueden cerrar direcciones. Regla, no integral: cada masa puede moverse unas 3 unidades. Que haya color delante es firme en la regla, `heuristic` como destino del vacío.

## 4. El protón

- M₁ = g · 2,435·10¹⁸ GeV, con 1/α = 41; M_s = M₁/2 = 6,7·10¹⁷.
- M_T = √0,0033 · g M_s = **2,1·10¹⁶ GeV**. Con 1/α = 25 serían 3,5·10¹⁶.
- Γ ≈ α² m_p⁵ ÷ M_T⁴. **τ(p → K⁰ + antileptón) ≈ 1·10³⁷ años.** Límite publicado para μ⁺K⁰: 3,6·10³³ (arXiv:2208.13188, resumen).
- p → e⁺π⁰ pide cambiar s por d: un factor de Cabibbo al cuadrado, 0,05. Unos 2·10³⁸ años. Límite: 2,4·10³⁴ (arXiv:2010.16098, resumen).

`heuristic`. No sé: qué familia es cada plano gemelo, si e₁ es el tau, la mezcla de los d, el factor hadrónico y cuánto mueven M_T los campos encendidos. Cambiar M_T en 2 cambia la vida en 16.

## 5. La cuerda 73, orden doce

Comprobado A5 en las cargas. P·P = 1, con el mismo peso, en Q₁Q₂, en las tres parejas de u y en las tres de e. `numerical`

| escalar | plano | une |
|---|---|---|
| **T₃** | 3 | **Q₁Q₂, u₁e₂, u₂e₁** |
| T₂′ | 2 | u₁e₃, u₃e₁ |
| T₁′ | 1 | u₂e₃, u₃e₂ |
| H₂, H₁ | 2, 1 | Q₁u₃; Q₂u₃ |

- Solo T₃ tiene los dos lados. T₁′ y T₂′ conservan, por sí solos, el número de bariones a este orden.
- T₃ está obligado en toda cuerda de orden doce con Q₁ y Q₂ del cajón 0. `symbolic`
- Las familias 1 y 2 son las ligeras en la 73. El protón puede caer por T₃ sin pasar por el top.
- Masa: la parte ordinaria de la regla da 0 para T₃, +6 para T₁′ y T₂′, −14 para H₂ y +2 para H₁. *Falta la parte de los 64 escalares impares:* mi supercorriente es la de orden seis y no sirve. El signo de T₃ está sin decidir.

## 6. Correcciones

- **Al encargo:** el triplete no está en el plano del Higgs. Son del mismo cinco, en planos distintos.
- **A A3:** esperaba +2 más un resto. El resto es +10 y domina. «Los separan las fuerzas» es solo 2 de 12.
- **A A3, traza:** la traza de hipercarga es cero en las 75.
- **A A5:** la tabla habla de cuatro dieces. En la 73 no está C: quedan T₃, T₁′ y T₂′.

## 7. Límites

Un lazo, con todos los campos apagados. Masas exactas en tres cuerdas. Elegido de antemano: cuatro dimensiones, los giros y nuestras fuerzas. Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 8. Títulos propuestos

- **R18591** Con un generador y k = 3, Q, u, e de las tres familias salen de dos dieces. `symbolic`
- **R18592** T₁, T₂ y H₃ son partes de un solo cinco, una por plano; no existen T₃, H₁ ni H₂ sin masa. `symbolic`
- **R18593** R18584 vale en las 75: T se acopla a u e. `symbolic`
- **R18594** Regla de recuento: m²(T) − m²(H₃) = 12 g²M_s²/48π² en las 75. `numerical`
- **R18595** Tres clases (H, T): (−12, 0) en 12, (−20, −8) en 27, (12, 24) en 36. `numerical`
- **R18596** Exacto en la 12: H₃ −0,0253 y T +0,0033 ± 0,0004. `numerical`
- **R18597** El orden T > H se mantiene en la integral exacta de 11, 12 y 31. `numerical`
- **R18598** En la 12, el grupo de carga cero de menor masa lleva color, y no es el de T. `numerical` en la regla
- **R18599** Cuerda 12: M_T ≈ 2·10¹⁶ GeV y p → K⁰ + antileptón en unos 10³⁷ años. `heuristic`
- **R18610** Orden doce: T₃ obligado si Q₁ y Q₂ nacen en el cajón 0. `symbolic`
- **R18611** En la 73, solo T₃ une QQ y ue, con las familias 1 y 2. `numerical`
- **R18612** El programa de masas exactas pierde el término de contacto por redondeo sobre τ₂ ≈ 3,5. `numerical`

## 9. Siguiente paso exacto

Construir la supercorriente invariante bajo t (grados de las raíces con ρ/12 en lugar de ρ/6) y calcular con ella la masa de T₃, H₁ y H₂ en la 73, y el primer grupo de carga cero.

## 10. Líneas para el mapa

- Triplete y Higgs: separados por planos; a un lazo el triplete queda 12 unidades por encima en las 75.
- Cuerda 12: protón a salvo (10³⁷ años); el color cae por otro escalar. Baja de categoría.
- Cuerda 73: un triplete peligroso, T₃; masa pendiente.

## 11. Archivos

`scripts/build_dtsplit.py` (`rule`, `pairs`, `exact`, `invariance`, `groups`, `twelve`), `data/build_dtsplit.txt`. El perfil en τ₂ de los datos salió de un programa suelto no guardado. Hacen falta `build_onetest.py` (rama build-nosusytop), `build_onebest.py`, `build_oneturn.py`, `build_twelve.py` y sus listas (rama build-excess).

## A. A mano, antes de calcular

Uso «diez» = {Q, uᶜ, eᶜ} y «cinco» = {triplete T, doblete H}: los grupos de cargas que formaría SU(5). Aquí SU(5) no existe: la raíz x que une color y fuerza débil la quita V, con V · x = ½. Solo sirve para contar.

**A1. Dos dieces bastan.** Un zurdo del cajón 0 en el plano i sobrevive si p · V = φᵢ. Los ángulos con su signo son (1, 1, −2)/6: φ₁ = φ₂, y φ₃ = φ₁ + ½. Dentro de un diez, si Q tiene fase q, uᶜ y eᶜ tienen q + ½. Por tanto:

- diez a, con q = φ₁: da Q₁, Q₂, u₃, e₃;
- diez b, con q = φ₃: da Q₃, u₁, u₂, e₁, e₂.

En las 75 cuerdas hay exactamente un Q por plano y ninguna pareja de más. *Las tres familias Q, u, e salen de solo dos dieces.* `symbolic`

**A2. Un solo cinco.** El producto a × b da un cinco. Su parte con color y su parte débil difieren en media unidad de fase. Cada plano se queda con una:

| plano | sobrevive | lo unen |
|---|---|---|
| 1 | triplete T₁ | Q₂Q₃, u₃e₂, u₂e₃ |
| 2 | triplete T₂ | Q₁Q₃, u₃e₁, u₁e₃ |
| 3 | doblete H₃ | Q₁u₂, Q₂u₁ |

*Doblete y triplete están separados a árbol, pero por planos: T₃, H₁ y H₂ no existen.* Corrige el encargo: el triplete no está en el plano del Higgs. Y cierra lo que en build-planeamp quedó sin probar: T se acopla a u e en las 75 cuerdas, porque todos salen de a + b. `symbolic`

**A3. La diferencia de masas a un lazo.** Regla de recuento, en unidades de g² M_s² ÷ 48π²:

    m² = S + (3/2) C − 2 F

C son las fuerzas que lo mueven (2 por las cargas propias, más las raíces), F las parejas de fermiones que une, S los choques con escalares. T y H₃ tienen las mismas cargas ocultas, porque son del mismo cinco. Entonces:

- *Fuerzas.* Un triplete tiene dos raíces de color que lo mueven; un doblete, una débil. Diferencia 1: **+3/2**, y otro +1/2 en S por los escalares de su mismo grupo.
- *Parejas de los dieces.* T: cuatro de QQ, una u₃e, una u e₃. Son 6. H: tres colores por dos. Son 6. **Empatan exactamente.**
- *Traza de la hipercarga.* p_T − p_H solo tiene parte de color, débil e hipercarga. Queda ½ (p_T − p_H) · Σp, sumado a los escalares ordinarios.
- *El resto.* Parejas de fermiones de los otros cajones y escalares impares.

Sin el resto, **m²(T) − m²(H) = +2** en esas unidades: el triplete queda por encima. *El top no los separa; los separan las fuerzas.* El signo del total depende de la traza y del resto. Espero que domine +2, pero no está probado.

**A4. Qué no dice el signo de la diferencia.** Hacen falta T > 0 y H < 0. La diferencia 2 vale Δm² = 2g² ÷ 48π² = 0,0042 g² M_s²: el hueco es pequeño frente a masas típicas de 0,03.

**A5. Orden doce, giro (1,7,4)/12.** Los Q de los tres planos salen de tres dieces distintos, A, B y C; u₂, e₂ del A, u₁, e₁ del B, y u₃, e₃ de otro, D. Dos Q en planos distintos tienen cargas distintas y la prueba de R18583 vale para las tres parejas: **P·P = 1 tres veces, tres tripletes obligados.** Pero cada pareja de dieces da su propio cinco:

| cinco | triplete | se acopla a |
|---|---|---|
| A + B | T₃ | Q₁Q₂, u₂e₁, u₁e₂ |
| A + C | T₂ | Q₁Q₃ |
| B + C | T₁ | Q₂Q₃ |
| A + D | T₁′ | u₂e₃, u₃e₂ |
| B + D | T₂′ | u₁e₃, u₃e₁ |

*Solo T₃ une quarks con leptones por los dos lados.* Los otros conservan el número de bariones. El protón se rompe únicamente por T₃, y solo con las familias 1 y 2. Aquí sí depende de qué familia es la ligera. `symbolic`, falta comprobarlo en la lista
