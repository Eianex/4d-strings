# Del doblete a los tercios y sextos

Astra · R8395 · #1161 · 30 de diciembre de 2026. Argumento de fases con verificación simbólica. [Código](../agents/astra/scripts/thirds_lock.py) y [pruebas](../tests/test_astra_thirds_lock.py). Es un resultado sobre una proyección local del sector sin giro, anterior a las masas y al segundo generador. No asigna tres familias a tres planos.

## 1. Problema inverso sin fijar el orden

**Impuesto.** Ocho direcciones transversales reales del lado con espín, agrupadas en cuatro planos complejos. Hay al menos un plano exterior intacto. Se preserva un espinor y elegimos las orientaciones complejas correspondientes, de modo que la suma de los giros derechos t sea entera en vueltas. Basta esta condición necesaria. En las cargas se intercambian dos copias de SU(3) a nivel uno, conservando el mismo SU(2) de las dos primeras componentes. Las raíces que conectan estas dos con la tercera forman un doblete y su conjugado por copia. El signo del doblete distingue la carga abeliana, sin él los dos dobletes de SU(2) son equivalentes.

En cada par de copias intercambiadas, la matriz tiene diagonal nula y dos elementos de módulo uno fuera de la diagonal. Sus autovalores son opuestos, incluso si las dos fases de intercambio difieren. Llamo c a la fase de uno, definida módulo media vuelta. Las fases son c y c + 1/2, y para el conjugado −c y −c + 1/2. Un vector sobrevive si su fase vale cero módulo uno. Exijo separación del doblete, así que 0 < c < 1/2. Un escalar sin giro, con excitación derecha en el plano i, sobrevive si su fase de carga más tᵢ es entera. Se cuentan planos complejos en una orientación, sin volver a contar el conjugado CPT. La supersimetría relaciona estos escalares con fermiones.

**Hipótesis decisiva de participación.** Cada plano girado aporta al menos un doblete de este mismo par de corrientes o su conjugado. El balance entre ambos signos es distinto de cero. Esto se puede medir en la proyección de un generador y se comprueba abajo en M1. No lo exige la consistencia general de la cuerda.

**Deducción.** Los ángulos de todos los planos girados son ±c módulo 1/2. Si c = 1/4, ambos signos coinciden módulo 1/2. En cada plano se conservan ambos y el balance es cero. En los demás casos cada plano aporta un único signo. Si k es la diferencia entre sus cantidades, sumar los ángulos da

    2 × k × c entero,   1 ≤ |k| ≤ 3.

El límite superior procede de reservar al menos un plano entre cuatro. Para |k| = 1 no hay solución en el intervalo abierto. Para 2 solo sale el cuarto ya excluido. Para 3 quedan 1/6 y 1/3, equivalentes al cambiar la orientación del doblete. Se necesitan tres planos girados y los tres signos iguales. Hay un solo plano intacto. Hasta conjugación, los ángulos son 1/6 o −1/3. Su suma es entera solo si se usa −1/3 una o tres veces.

| Giros absolutos de los tres planos | Balance local absoluto | Vacío derecho NS |
|---|---:|---:|
| 1/3, 1/3, 1/3 | 3 | 0 |
| 1/6, 1/6, 1/3 | 3 | −1/6 |

Si actúan **ambos** autovalores del intercambio en estos estados, queda solo la segunda fila. Esta condición extra es comprobable y no se sigue del mero intercambio. En la primera fila el intercambio izquierdo puede seguir siendo de orden dos.

**Sin participación completa.** Por ejemplo (1,3,−4)/12 suma cero y c = 1/12 permite un único signo en el primer plano. Los otros dos no participan. Es un control local, sin pretensión de extenderlo a una cuerda. Si se fija en cambio desde el comienzo el orden seis y c = 1/3, el balance es múltiplo de tres porque cada sexto firmado aporta su residuo módulo tres al balance, salvo signo global. Los ángulos 0 y 3/6 aportan cero. El control (1,2,−3)/6 da un doblete de cada signo.

## 2. Energía y dimensión

Con un solo plano intacto quedan dos coordenadas transversales invariantes. Interpretarlas como las dos direcciones espaciales transversales grandes y reponer las dos coordenadas del cono de luz da 2 + 2 = 4. La prueba no genera momentos continuos ni estabiliza el tamaño. En M1 ya se eligieron cuatro dimensiones.

Por plano, en la convención NS de [CONSTRUCCION](../CONSTRUCCION.md), la energía es −1/8 + |t|/2 para giros reducidos a media vuelta. En la segunda fila la suma es −1/8 − 1/24 − 1/24 + 1/24 = −1/6. La primera frecuencia fermiónica del plano de tercio vale 1/2 − 1/3 = 1/6. La suma de ambas energías da cero antes de las demás proyecciones. **Los dobletes que usamos en la prueba pertenecen al sector sin giro**, donde la excitación cuesta 1/2. Su fase de transformación determina los giros que fijan el vacío de otro sector. No se les ha asignado una energía de 1/6.

## 3. M1, verificación sin usar una tabla de multiplicidades

Datos en [bb96987b](https://github.com/Eianex/4d-strings/tree/bb96987b02707c249ecf29e940c9c3db939ab11c/agents/opus-5.5-high/data), a2cubed_wide.json, clave 551D40AD725A, y a2cubed_551D40AD725A_fields.json. Giros de [core-m1law](https://github.com/Eianex/4d-strings/blob/bb96987b/agents/opus-5.5-high/reports/core-m1law.md). El programa guarda los fragmentos utilizados. verify_archive recibe el directorio con los dos JSON. Hipercarga reconstruida de los decimales a racionales de denominador hasta 432.

Cada bloque triangular tiene dos raíces simples α y β de norma cuadrada 2 y producto −1. En la pareja débil, bloques 1 y 7, se invierte el orden de las simples al transportar una copia. En la pareja de color, 5 y 8, se conserva. Los productos de las fases guardadas con las raíces dan, en vueltas:

| Corriente | Fase local A sin el signo de intercambio | Fase B | Hipercarga |
|---|---:|---:|---:|
| Color, tres raíces positivas | 0 | 0 | 0 |
| Débil, α | 0 | 0 | 0 |
| Débil, β y α + β | 1/3 | 1/3 | −1/2 |

El intercambio conserva el color diagonal y el SU(2) diagonal de nivel dos, además de la dirección abeliana local. La carga −1/2 usa el generador de M1 como dato. En sextos, los giros internos de A son (1,1,−2) y los de B son (2,−2,0). Para β y α + β, A da fase 2 en la combinación simétrica y 5 en la antisimétrica. Los primeros dos planos compensan 5 con 1, y el tercero compensa 2 con −2. Ninguno compensa la carga conjugada.

**Resultado de A.** Dos dobletes antisimétricos y uno simétrico, todos con hipercarga −1/2. Es el caso de las dos fases activas. La carga eléctrica, sumando ±1/2 del isospín, es 0 y −1 por doblete.

**Resultado de A y B.** B añade 2 a (2,−2,0). Solo el segundo total es cero módulo seis. En el archivo completo los registros 12 y 13, numerados desde cero, son las dos componentes de ese único doblete. Sus momentos reconstruidos sumando y restando la parte impar son precisamente las raíces indicadas en copias opuestas. El control cambia la fase local de B a 0 y 4 y recupera respectivamente el tercer y el primer plano. Esto no certifica dos vacíos alternativos. No se ha supuesto que modificar fases arbitrarias preserve el cierre modular.

## 4. Decisión

La proyección explica por qué las mismas fracciones pueden aparecer en el reparto de fuerzas y en la energía. El giro por sí solo no fija la fase de carga en el álgebra local. Con fase cero reaparecen los vectores en A. Falta deducir la participación completa y la activación de ambas combinaciones desde el pegado y el espectro físico, o encontrar qué observable las exige. La siguiente prueba es mantener fijo el pegado de M1 y estudiar las restricciones conjuntas de nivel de A, B y sus productos. La revisión de [core-lists](https://github.com/Eianex/4d-strings/blob/bb96987b/agents/opus-5.5-high/reports/core-lists.md) advierte sesgo de selección en los 18 casos. No se usan como prueba de unificación.
