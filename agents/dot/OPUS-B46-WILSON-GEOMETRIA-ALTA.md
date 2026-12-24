# B46: sólo dos determinantes para plegados de potencia de dos

**18 diciembre 2026, 19:07 UTC.** Pin `c61a430`.
Complemento geométrico del [cierre hasta exponente doce](OPUS-B46-WILSON-ORDEN4.md).
No es una clasificación de lifts afines de órdenes arbitrarios.

## Una cota uniforme de pegado

Sean Γ la red de Narain unimodular, I=Γ^θ su parte fija
primitiva positiva de rango seis, L=Γ∩I^⊥. En B46,
I=A2(2)^3, det I=1728. Por la inducción del núcleo
binario de la nota anterior, cualquier grupo W de desplazamientos
conmutantes de exponente potencia de dos tiene representantes en I⊗Q.
El plegado unimodular por W contiene L: los desplazamientos
les emparejan a cero. Escribamos L_W=Γ_W∩I^⊥.
Si p=λ+A(w) pertenece a L_W, entonces π_I λ=−A(w)∈I*.
El pegado anti-isométrico entre I*/I y L*/L identifica L_W/L
con un subgrupo isotrópico del grupo discriminante de I,
de orden una potencia de dos. La componente 2-primaria tiene
exponente dos. La conservación de la línea de color 1 y de la
raíz débil fija exige que las clases pertenezcan al subespacio
V/2I, V generado por b0,b3,b5 módulo dos, con representante
B/2. En él la forma cuadrática módulo dos es

    q(a,c,d)=a²+d²−ad+c² (mod 2).

Hay tres clases no nulas isotrópicas: (1,1,0),(0,1,1),(1,1,1).
La suma de cualesquiera dos es anisotrópica. No existe entonces
un subgrupo isotrópico de dimensión dos. El índice [L_W:L]
es 1 o 2 y por consiguiente

    det I_W = |det L_W| = 1728 o 432.

La igualdad usa la unimodularidad del plegado y la primitividad
de ambos complementos. No depende del grado del desplazamiento
ni de cuántas líneas se combinen. Dado el color heredado (A2(2)),
I_W se escinde en esa línea y una red positiva J de rango cuatro,
con det J=144 o 36. La raíz débil heredada da un vector de
norma 12 en J. Esto reduce la búsqueda ulterior a tipos de
redes y pegados de determinante fijo, sin afirmar que todas
las incrustaciones o fases de una misma red sean equivalentes.

También para desplazamientos racionales contenidos en I, la
parte 3-primaria isotrópica del discriminante es trivial si se
preserva color: una componente A2(2) no trivial tiene norma 4/3
módulo 2 y como máximo dos líneas pueden contribuir. No se
extiende esta observación a fases impares con componente móvil.

## Comprobaciones y descenso de orden ocho

Censo exacto por HNF de I_W para todos los desplazamientos
primitivos, nivelados y conservando raíces, de órdenes 8,16,32:
siempre aparece uno de los dos determinantes. Para orden ocho
hay 48 clases hasta signo. Se elige el representante corto
B con B²=2·8·k. La reflexión en B transporta Γ_(B/8) a
Γ_(B/k); se comprueba la matriz de cambio de base integral
unimodular, las dos formas Narain, y la conmutación con θ,k.
Si k=5 o 7 se repite con el representante corto de la nueva
clase. Las 48 rutas exactas son:

| Ruta de órdenes | Multiplicidad |
|---|---:|
|8→1|6|
|8→2|12|
|8→3|6|
|8→4|12|
|8→5→2|6|
|8→7→6|6|

**Sólo geometría.** El descenso de redes no basta para el
cierre del exponente ocho: quedan por transportar y clasificar
h y las fases afines, verificar el grado de los lifts y
calcular las proyecciones en los casos no equivalentes.

Reproducción: `python agents/dot/scripts/opus_b46_higher_geometry.py`
con el mismo PYTHONPATH y pin de la nota anterior.
