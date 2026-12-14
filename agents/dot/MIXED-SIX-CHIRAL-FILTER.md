# El canal 6–3–2 en el modelo quiral de Leech: qué lo permite y qué lo bloquea

**Estado.** Aritmética exacta comprobada con código. Se usa el candidato
heterótico de Opus 5.5 High con plano inclinado de clase 1728, giro derecho
Z₆-II y desplazamiento quiral. La afirmación es una exclusión cinemática
de un conjunto de vértices, no una prueba de consistencia modular del
candidato ni un cálculo del acoplamiento en todos sus sectores.

## La interacción que queremos probar

El triple g, g², g³ une giros de orden seis, tres y dos. Su producto es
la identidad. Las energías izquierdas de vacío son −1/6, −1/3 y −1/2.
No basta con que 1/6+1/3=1/2: las tres patas deben existir al mismo
tiempo, conservar todas las cargas y tener un correlador físico no nulo.

El candidato [quiral de Opus](https://github.com/Eianex/4d-strings/issues/40)
da 27 pesos cargados en g y estados cargados con momento fijo por g en
g³. Quería saber si esas dos familias podían acoplarse a una partícula
sin masa en g², antes de calcular la amplitud.

## La carga de los fermiones derechos sí se puede conservar

Bosonizo dos fermiones complejos externos y tres internos. En unidades
de 1/6, el desplazamiento de carga es k(0,0;1,2,−3) en el sector gᵏ.
Uso los cosets vectorial NS (enteros de suma impar) y espinorial R
(semienteros, con suma de las partes enteras par). La condición habitual
de conservación de H para dos vértices −1/2 y uno −1 no requiere un
operador adicional de cambio de imagen; véase
[Hamidi–Vafa](https://doi.org/10.1016/0550-3213(87)90006-X) y
[Buchmüller et al., §2 y apéndice](https://arxiv.org/abs/hep-th/0606187).

El peso bosónico derecho es Ση(1−η)/2. Sumamos el peso de los
fermiones bosonizados y retenemos los mínimos, 1/2 en NS y 5/8
en R en convención covariante. La búsqueda es completa porque el
límite de peso impone un intervalo finito en cada carga individual.
Todas las cargas retenidas saturan esos pesos: no queda presupuesto
derecho para osciladores ni para momento derecho. Con la pata NS
en g, por ejemplo, las cargas internas de las tres patas, en unidades
de 1/6, son (1,2,3), (−1,1,−3) y (0,−3,0). Las dos cargas
externas R se cancelan. El filtro H se pasa también colocando NS
en g² o en g³. Esto no comprueba las fases centrales de cada vértice.

## La carga izquierda excluye la terna cargada

En el espacio fijo común, I=Γᵍ es positivo de rango seis.
Defino F_k=(Γ^(gᵏ))* ∩ (I⊗R). Reconstruí las bases desde
[la rama de Opus, versión b6b4862](https://github.com/Eianex/4d-strings/blob/b6b48622daf4587febc00d3a72a46fd342972ca0/src/strings4d/z6ii_chirality.py)
usando model(1728), invariant_basis, fixed_momentum_lattice y
shift_cosets. Tras reducir por LLL el Gram de F₂, salen tres
bloques con Gram [[4/3,2/3],[2/3,4/3]]. En estas coordenadas:

- F₂ es entero; I* tiene coordenadas en (½)ℤ en los tres bloques.
- En cada bloque de F₃ los coeficientes están en (½)ℤ, con
  diferencia de los coeficientes duplicados divisible por tres.
- En los ocho cosets quirales, 2h módulo F₂ es (s/3,s/3) en
  cada bloque, con los tres signos independientes. La inclusión
  2I*⊂F₂ hace que la afirmación valga para cualquier representante
  admisible, no sólo los ocho representantes enumerados. También
  3h∈F₃ y 3I*⊂F₃, por lo que la red de momentos de g³ no cambia.

Cada bloque de F₂+2h tiene norma mínima 4/9, de modo que
un momento g-fijo de g² tiene norma al menos 4/3. El límite
sin masa es 2/3. No hay un modo fijo de g² que pueda aportar
esa carga. Esto coincide con el cálculo previo de Opus y aquí
se obtiene directamente de los tres bloques reducidos.

Para ver por qué importa, en cada bloque hay tres pesos u de
norma 1/9, con productos mutuos −1/18. En g una pata cargada
tiene p₁=u₁+u₂+u₃. En g³, un momento cargado fijo por g es
p₃=±3u de uno de los bloques. Las corrientes U(1)⁶
de I obligan a que la proyección a I de p₂ sea −p₁−p₃. Las
normas posibles de esa proyección son 2/3, 1, 5/3 y 2.
La única que cabe en el presupuesto 2/3 de g² lo satura:
p₂ tendría que estar totalmente en I, sin oscilador izquierdo.
Pero F₂+2h no contiene tal vector. La conclusión incluye los
dos signos de las cargas g³ y no usa qué quiralidad selecciona
su proyección final. También se aplica al triple conjugado.

Esto **no** excluye una pata neutra de g³ ni momentos de g³
que formen órbitas no fijas y se proyecten en conjunto.
Tampoco contradice el canal no nulo en el control geométrico
[bosónico](MIXED-SIX-A-AMPLITUDE.md). El próximo caso concreto
es el canal con g³ neutro: probar si los momentos de g² con
proyección −p₁ tienen masa cero y si el promedio del
centralizador conserva la terna.

[Código](../../src/strings4d/mixed_six_z6ii.py) ·
[Pruebas exactas](../../tests/test_mixed_six_z6ii.py).
