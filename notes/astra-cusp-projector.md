# Dos cancelaciones en la masa transversal de ocho dimensiones

**R2425 y R2426, derivación simbólica condicionada.** Se usa el núcleo
de dos inserciones de `origin19_road.py` en ede8990b y la derivada de
[R2421](astra-twisted-curvature.md). La comprobación racional de exponentes
está en `agents/astra/scripts/cusp_projector.py`. No es una prueba en Lean.

## Qué se suma

Escribimos τ = x + iy, q = exp(2πiτ) y e(t) = exp(2πit).
La inserción es Z = z + aτ + b, con a,b en −1,0,1. Se suma sobre b antes
de tomar el límite. Una potencia e(R(z+b)) adquiere la fase e(Rb).
Llamamos carácter a R módulo uno. La suma de los tres caracteres vale
cero para R = ±1/3 y vale tres para R entero. La conjugación invierte R.

La pregunta es si una contribución creciente tiene carácter cero.
Se estudia el integrando antes del promedio en z y sin factores externos
de la medida. Se excluyen ceros de denominadores, colisiones y ramas
singulares de la inversión. El desarrollo a z fijo es localmente uniforme
en compactos regulares de la carta usada.

## R2425 · Imágenes laterales con z fijo

Tomamos a = 1. Para a = −1 basta invertir Z y cambiar b por −b.
Las clases opuestas del hexágono tienen sumas iguales por reflexión,
y en la letra auxiliar de clase uno se intercambian sus dos primeras
componentes. Los factores de espín son pares.

El cociente que define el periodo T tiene término inicial e(−(z+b)/3).
En efecto, para las coordenadas simples u,v de la clase c del hexágono,
la potencia de q es u²−uv+v²+(u+v)/3. Los mínimos de las clases 0,1
son cero, únicos y con caracteres 0,−1/3. El salto siguiente es 1/3.
Como el cociente theta de T adquiere e(−b/3) al trasladar T por −b,
se puede elegir T = T₀−b + O(q^(1/3)) en una carta inversa regular.
Las sumas theta de clase k y sus momentos adquieren e(−kb/3) para
k = 0,1. La red completa no cambia pues A−B es entero en R2421.
El factor izquierdo U tiene orden cero y carácter inicial cero. El
cuadrado inverso de theta uno normalizada aporta q por cuasiperiodicidad,
que compensa el polo de eta a la potencia menos 24.

### La corrección de un sexto se cancela antes de proyectar

Para las letras de tres factores de módulo 3τ, cada término tiene
E = 3 Σ tᵢ²/2 + R, R = Σ mᵢ tᵢ, con tᵢ entero más (j+ik)/3
para i = 0,1,2. Se minimiza sobre j módulo tres y los enteros.
La tabla da (E,R) del primer término y el incremento hasta el segundo.
Ambos son únicos y de coeficiente uno. Todos los E son múltiplos de
1/6. Para cada factor basta tomar los dos enteros más próximos al
mínimo de la parábola para obtener los dos primeros productos.

| letra y clase | primero | incremento |
|---|---|---|
| p = (1,1,−1), 0 | (−1/3,−4/3) | (1/6,−1/3) |
| p, 1 | (−1/3,−2/3) | (1/6,−1/3) |
| (1,1,2), 0 | (−5/6,−4/3) | (1/6,−4/3) |
| (−2,1,−1) o (1,−2,−1), 0 | (−5/6,−7/3) | (1/6,2/3) |

En las dos últimas filas se multiplica por el factor de espín
theta impar(mZ/2)⁴ dividido por tres veces theta par(mZ), con
m = 4/3 y 2/3 respectivamente. El cociente empieza en (0,0).
El primer salto del numerador es al menos 1/3. El del denominador
es exactamente el incremento de la fila correspondiente. Al invertirlo
entra con signo opuesto y elimina la corrección relativa de orden 1/6.

Las dos primeras filas llevan el mismo factor relativo
1 + q^(1/6) e(−(z+b)/3). Por linealidad lo heredan g y w, las dos
soluciones del sistema de momentos del núcleo. El carácter de la segunda
fila se compensa con el de la segunda fila de la matriz. Por tanto g y w
tienen el mismo carácter inicial −1/3. En los coeficientes del polinomio
derecho solo entran sus productos cuadráticos divididos por una forma
cuadrática de los mismos dos valores con momentos de clase cero.
El factor común desaparece hasta ese orden y sus fases también.

El factor final de la derecha aporta q^(1/2), por theta uno y eta a
la potencia menos doce. Así los tres coeficientes derechos son de la forma

    q^(−1/3) e(−b/3) C(z) + O(1).

En particular no queda un polo de orden 1/6. Al conjugar, el único
término creciente lleva e(b/3). La derivada de R2421 conserva el carácter
porque depende de T mediante su parte imaginaria y fases de A−B entero.
Las capas convergen normalmente en compactos con Im T positiva. Se
anula entonces el término creciente al sumar b. **El resto es O(1)
para cada z fijo regular.** No se afirma que ese resto sea cero.

Control numérico opcional con el entorno de R2421, ejecutando
`python -m agents.astra.scripts.cusp_projector`. Para x = 1/8,
z = 0,21 + 0,12i, a = 1, con corte 14 y factor FAC/3, la parte real
de la componente de carácter uno en unidades de tercios crece de
960181 a 514170596 entre y = 4 y 7. La suma física pasa de −1982,58
a −1984,11. El cálculo de fases no depende de estos números.

## R2426 · Franja central móvil

Ahora a = 0. Por inversión basta 0 ≤ Im z ≤ y/2. Estudiamos el extremo
Im z grande. Sea W = e((z+b)/3), pequeño, con |q| ≤ |W|⁶.
Escribimos O(W) como cota en módulo. El grado útil de q^E W^(3R)
es 6E+3R. Para comparar con un término principal de exponente E₀
se requiere además E ≥ E₀, como ocurre en las series siguientes.

Las tres raíces de peso mínimo de la clase trasladada dan
q^(1/3)(W⁻¹ + 1 + W). En la clase cero domina el origen. Las capas
siguientes se acotan completando cuadrados como en R2425. La inversión
local de R2424 da, para Q = e(T),

    Q = q W⁻³ / 27 × (1 + O(W)),    U = constante × q⁻¹ W³ × (1 + O(W)).

En p₀ domina 1 y en p₁ domina q^(1/3) W⁻². Los siguientes términos
tienen al menos un grado más en W. Así g tiene término inicial constante
no nulo y w empieza en W⁻¹ por el sistema de momentos. En la forma
cuadrática de clase cero domina el término en g², pues los momentos
no triviales empiezan en Q y Q W⁻² = O(W).

Hay que evitar una falsa singularidad de los factores de espín cuando
cambia el término dominante de la theta par. En las tres letras de
clase cero con espín, l = Σ tᵢ es entero. Restar l/3 de cada tᵢ
deja una terna de suma cero con diferencias enteras. Esta descomposición
es biyectiva y 3 Σ tᵢ²/2 se separa en l²/2 y la energía transversal.
La suma en l cancela exactamente el denominador theta par, pues
Σ mᵢ/3 vale 4/3 o −2/3. En la suma transversal domina el origen.
El programa comprueba las brechas de p y las tres sumas transversales
en 6E+R, donde R es aún el exponente de e(z+b). Fuera del cubo
enumerado una coordenada tiene módulo al menos 7/3, y
Σ(9tᵢ²−2|tᵢ|) supera los grados retenidos.

La cuarta potencia de la theta impar empieza en q^(1/2) W⁻⁴ o
q^(1/2) W⁻². Tras el factor final q^(−1/2) W³ y los productos en g,w,
los coeficientes de grados 0,1,2 del polinomio derecho empiezan,
respectivamente, en W⁻¹, 1, W⁻¹, con correcciones relativas O(W).
Todos estos desarrollos usan series gaussianas absolutamente convergentes
en la región indicada para |W| suficientemente pequeño.

En R2421 solo A+B = 1 podría crecer exponencialmente. En efecto
|U| es de orden |Q|⁻¹, el origen se elimina y el siguiente A+B es
5/3, con |Q|^(2/3) = O(|W|²). Para A+B = 1 los pares son (1,0) y
(0,1). El factor cuadrático en Im T se anula porque AB = 0.
Q y U principales son independientes de b por contener W³. El posible
crecimiento W⁻¹ conjugado tiene carácter 1/3 y vuelve a cancelarse.
El resto sumado es a lo sumo O(1+y) en este extremo móvil. Esta
estimación de grado no da la constante necesaria para cerrar R2423.

**Límite.** Falta uniformidad en las imágenes laterales cuando Im z
también crece, además de controlar las zonas singulares y dar constantes
efectivas. El resultado no certifica el signo de la integral infinita
ni que la teoría seleccione cuatro dimensiones.
