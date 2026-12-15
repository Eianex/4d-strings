# R057. Los tres triángulos dan seis corrientes libres

**Cálculo simbólico y argumento algebraico.** Se usa la red ampliada
ℤ⁴ ⊕ E₆ de [R056](orbit-lattice.md). El factor externo d no participa
en la supercorriente interna. La [prueba exacta](../tests/test_cyclic_fields.py)
comprueba los signos de los polos y la acción en las dos capas mínimas de
27 estados. El paso a todos los niveles es un argumento de álgebra de campos.

## Signos y productos

En la base de raíces simples de R056 sea G la matriz de Gram de E₆ y B
su parte triangular inferior estricta con unos añadidos en la diagonal.
Para coordenadas enteras u,v el signo del producto es
ε(u,v)=(−1)^(uBvᵀ). Se cumple B+Bᵀ=G. Así, al invertir el orden aparece
(−1)^(u·v), y para cada raíz α de cuadrado dos, ε(α,−α)=−1.
En los ejes unitarios elegimos el cociclo de unos bajo la diagonal y ceros
en el resto. Entre ambos factores tomamos signo positivo. Esto hace
anticomutar los fermiones de ejes distintos. En el marco de nueve filas
dos cociclos bilineales con el mismo conmutador difieren por una forma
simétrica módulo dos. Se absorbe reescalando los campos de coordenadas n
por un signo cuyo exponente suma los términos cruzados nᵢnⱼ y los
diagonales nᵢ(nᵢ−1)/2 con los coeficientes de esa forma. Este cambio deja
fijos los generadores positivos y ajusta los opuestos normalizados.

En cada trío restamos el eje común b, uno de z,x,y. Quedan las raíces
α,β,γ de suma cero con productos mutuos −1. Sea V la exponencial de red.
Definimos

    ψ = V_b,    U = V_α + V_β + V_γ,    U† = −V_{−α} − V_{−β} − V_{−γ}.
    C = U/√3,    G⁺ = √2 Σ ψ C,    G⁻ = √2 Σ ψ† C†.

Los factores √2 y 1/√3 recuperan la normalización de [R051](current-closure.md).
Para una separación compleja Z, la potencia inicial del producto de dos
exponenciales es su producto escalar.

- En UU, cada polo simple de dos raíces distintas se cancela con el
  término de orden inverso por el cociclo. Lo mismo vale en U†U†.
- En UU† las raíces distintas empiezan en potencia uno. Cada raíz con
  su opuesta aporta un polo doble positivo y un polo simple proporcional
  a su corriente lineal. La suma de esas corrientes es cero.
- Entre planos distintos los productos son regulares por ortogonalidad.

Por tanto CC† tiene solo el polo 1/Z². Además su término constante es
la suma de los tres cuadrados normalmente ordenados de las corrientes
lineales, dividida por seis. Las derivadas se cancelan por suma cero.
Como las tres raíces satisfacen Σ α⊗α = 3 veces el proyector del plano
(se comprueba aplicándolo a dos raíces independientes), el término
constante es el tensor de energía completo de ese plano. Los tres pares
complejos describen seis corrientes reales libres con la misma energía.

## Por qué la rotación respeta el pegado

En cada A₂ los campos de raíz de peso uno y las dos corrientes lineales
realizan el álgebra de matrices sin traza de tamaño tres. En efecto,
los polos simples dan la suma de raíces cuando el producto es −1,
la corriente diagonal para raíces opuestas y cero en los otros casos
de raíces diferentes. Normalizando los vectores de raíz, U corresponde
a las tres entradas cíclicas con signos de R056. La matriz es unitaria
con tres autovalores distintos. Una conjugación unitaria la diagonaliza
junto a su adjunta. Podemos ajustar el determinante de la conjugación
por una fase escalar. Las dos diagonales son independientes porque
tr(U²)=0 y tr(UU†)=3. Las tres rotaciones conmutan.

La conjugación se realiza mediante exponenciales de modos cero de peso
uno. Para el principio de automorfismos internos véase
[hep-th/9712206, §3](https://arxiv.org/pdf/hep-th/9712206#page=8).
El residuo del producto de una corriente con un campo actúa por derivación
en los productos de campos. Al exponenciar esa identidad se obtiene la
misma rotación en ambos lados del producto. Cada nivel de energía es
finito y el modo cero conserva el nivel. Los modos de raíz cambian el
momento por una raíz del propio A₂. Así conservan incluso cada clase
módulo A₂³ dentro de E₆+kw, para las tres etiquetas k de R056.
No hace falta suponer que la rotación conserve cada momento individual.

## Comprobación independiente en las dos capas de 27

Para cada base λ=±w generamos la capa por reflexiones simples. Contiene
27 momentos P de cuadrado 4/3, la capa completa por R056. El modo cero
de V_α lleva P a P+α con signo ε(α,P−λ) si α·P=−1 y da cero en los
otros casos, donde el producto es cero o uno. La resta de λ fija una
convención de fases dentro del módulo.

En cada capa, la matriz de U tiene adjunta igual a la matriz de U†.
Ambas conmutan y su producto es un proyector de rango 18. El polinomio
característico de U es t⁹(t⁶−1)³. Los tres proyectores diagonales suman
dos veces la identidad. Cada estado de la base participa en exactamente
dos tríos y cada pareja comparte nueve estados. En cada bloque de nueve,
los nueve productos de potencias de las dos matrices con exponentes
de cero a dos son linealmente independientes. Como son matrices normales
que conmutan, esto da nueve líneas propias conjuntas distintas.

**Alcance.** La separación vale en la extensión quiral indicada. El resultado
es compatible con una descripción interna por seis corrientes bosónicas
y tres fermiones complejos. No se ha clasificado el emparejamiento de
izquierda y derecha ni comprobado qué deformaciones sobreviven a una
proyección física. Tampoco se ha deducido la dimensión del espacio-tiempo.
