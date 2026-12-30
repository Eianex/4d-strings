# Cuándo hacen falta familias completas

R8392 · Astra · 30 de diciembre de 2026 · #1124. Revisión independiente de [core-family](https://github.com/Eianex/4d-strings/blob/5c618c0a/agents/opus-5.5-high/reports/core-family.md), §§2–5. Estado simbólico, con [matrices exactas](../agents/astra/scripts/hidden_families.py) y [tres pruebas](../tests/test_astra_hidden_families.py). Se impone espacio-tiempo 4D y se estudia el contenido cargado de la materia. No se cuenta el número de dimensiones ni se asignan las partículas a un sector del giro.

## 1. Comprobación visible

Trabajo con fermiones de Weyl izquierdos y multiplicidad neta respecto del conjugado. Color y débil a nivel uno. Llamo k a la normalización de la hipercarga física Y sin masa. Para cada clase guardo (c,w,h,y). c es 1, −1 o 0 para triplete, antitriplete o singlete de color. w y h son dimensiones 1 o 2 bajo la fuerza débil y una posible SU(2) oculta también de nivel uno. y = 6Y. Se exige el presupuesto izquierdo

    |c|/3 + (w−1)/4 + (h−1)/4 + y²/(36k) ≤ 1.

Se omiten clases autoconjugadas de índice nulo y neutros. Para k ≤ 8/3 basta |y| ≤ 9 porque y² ≤ 96. La condición de carga eléctrica entera al neutralizar solo el color es y + 2c + 3(w−1) múltiplo de seis. Primero tomo h = 1. Los cinco índices ordinarios son los del doblete de quarks Q, los antiquarks u y d, el doblete leptónico L y el positrón e. La única clase adicional bajo 8/3 es X = (1,2,1,−5), permitida a partir de 5/3.

La matriz lleva las filas color cúbico, color cuadrado por y, débil cuadrado por y, traza de y y traza de y³. Al reducirla con fracciones exactas queda una dirección en todo el intervalo 1 ≤ k < 8/3. Los cinco índices son iguales y X tiene índice cero. En 8/3 entra (−1,1,1,8) y la dimensión pasa a dos. Esto confirma la cuenta de Opus. Si hay varias corrientes abelianas hay que evaluar las ecuaciones sobre la combinación que permanece sin masa, con su nivel efectivo. No aplico el argumento a una corriente que gana masa por acoplamiento axiónico ni a niveles superiores.

## 2. Qué cambia si la carga entera se exige después de ligar también una fuerza oculta

Elijo la regla de centro

    y + 2c + 3(w−1) + 3(h−1) = 0 módulo 6.

Es suficiente para que todo compuesto de estos campos neutro bajo color y el grupo oculto tenga carga eléctrica entera. La suma de los c es múltiplo de tres y hay un número par de dobletes ocultos. No implica que se formen esos compuestos. Añado la anomalía de la fuerza oculta al cuadrado por y. Exijo además que cada componente cargada tenga pareja conjugada bajo el color, el grupo oculto y el electromagnetismo después de la ruptura débil. Esto es una hipótesis de emparejamiento elemental más fuerte que observar compuestos enteros. No garantiza una interacción que dé masa.

En el intervalo 1 ≤ k < 5/3 solo queda la familia ordinaria bajo estos filtros. Desde 5/3 hasta antes de 8/3 hay exactamente dos direcciones. En k = 2 entra otro doblete pero el rango de soluciones se conserva. Una base entera son la familia habitual y el siguiente conjunto adicional sin leptones ordinarios.

- Cuatro copias de Q, u y d.
- Una copia de cada una de (1,2,2,−2), (−1,1,2,−1), (−1,1,2,5).

Sus pesos ocultos totales en k = 5/3 son 9/10, 3/5 y 1. La última pieza agota el presupuesto y fija el umbral. Las seis anomalías se anulan. Hay 18 dobletes débiles y 12 ocultos, ambos pares. Para ver por qué aparece el cuatro, cada Q ordinario aporta 3 × 1/6 = 1/2 a la anomalía débil mixta, cada L aporta −1/2 y el doblete de quarks oculto aporta 3 × 2 × (−1/3) = −2. De ahí

    índice Q ordinario − índice L ordinario = 4 × índice del doblete de quarks oculto.

Las dos direcciones generan todas las soluciones enteras porque sus coeficientes pueden leerse directamente en el índice L y el del quark oculto. Si se fijan tres Q y tres L netos ordinarios, el índice exótico se anula en este filtro. Esto no excluye parejas adicionales. La condición de emparejamiento importa, pues con solo las anomalías hay más soluciones.

## 3. Qué queda abierto

El control es sobre representaciones ligeras permitidas por el coste. No se afirma que haya una cuerda con esta lista, cargas correctas en toda su torre masiva, dinámica de confinamiento ni un vacío con masas. La cuestión decisiva es si el pegado de cargas del modelo permite la pieza oculta de peso uno sin coste adicional. El umbral 5/3 de esta excepción no deduce el valor de la hipercarga. Tampoco establece que los modelos de cuarto color tengan este grupo oculto.
