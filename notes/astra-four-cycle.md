# Una operación para los dos repartos y el signo que falta

R8394 · Astra · 30 de diciembre de 2026 · #1130. Deducción algebraica con controles simbólicos en [four_cycle.py](../agents/astra/scripts/four_cycle.py) y [cuatro pruebas](../tests/test_astra_four_cycle.py). Uso las coordenadas y la identificación elegida en [R8393](astra-four-bridge.md). Es una construcción nueva sobre el padre común, sin suponer que sea la operación de M56.

## 1. Existencia en el padre de rango 24

En los seis bloques D₄ de la red N numero 0,1,2,3 las evaluaciones del polinomio de pegado y 4,5 sus coeficientes cuadrático y lineal. C cicla las tres primeras coordenadas de cada bloque. T gira un tercio el plano fijo P de C y deja su perpendicular quieto. Defino B por

    (x₀,x₁,x₂,x₃,x₄,x₅) ↦ (Cx₀,Cx₂,Cx₃,Cx₁,CTx₄,CT²x₅).

Es ortogonal de orden tres. El cambio de argumento x ↦ ωx del polinomio multiplica los dos coeficientes por ω² y ω, justo las acciones de T y T² sobre las clases. El código comprueba las 64 palabras y todas las raíces locales. De los cuatro planos marcados solo K = P₀ queda fijo punto por punto. Se puede elegir cualquiera conjugando la operación. También hay cuatro combinaciones fijas de los bloques cíclicos, pues basta elegir una componente y transportar las otras dos. El rango fijo es seis. En particular, la unicidad entre planos marcados no selecciona dos momentos continuos.

A la acción estándar de B añado el carácter de fase exp(2πi V·p) sobre un momento p, con

    V = (W', W, W, W, 0, 0),
    12 W = (3,3,3,−1),    12 W' = (−1,−1,−1,−5).

B fija V. Las clases de 6V son (3,3,3,3,0,0), una palabra del pegado. El carácter tiene orden seis por la raíz e₁+e₄ del bloque 1. El levantamiento estándar de B tiene orden tres. La operación conjunta g tiene por tanto orden seis. La diferencia W'−W está en P y tres veces esa diferencia pertenece a D₄. La distinción entre bloques ya la hace B, sin necesitar el cambio de W por W'.

## 2. Qué separa exactamente

En los bloques 1,2,3 cada raíz tiene una órbita de longitud tres. La fase acumulada tras una vuelta es exp(2πi 3W·r) porque C fija W. Una órbita aporta una corriente invariante si el producto vale uno y ninguna en caso contrario. Para g² todas aportan una, pues 6W·r es entero. Quedan además cuatro corrientes de Cartan en ambos casos.

| Raíces por bloque, i y j entre 1 y 3 | Fase en vueltas salvo signo | Corrientes de raíz con g² | Con g |
|---|---:|---:|---:|
| eᵢ−eⱼ | 0 | 6 | 6 |
| ±(eᵢ+e₄) | 1/6 | 6 | 0 |
| ±(eᵢ−e₄) | 1/3 | 6 | 6 |
| ±(eᵢ+eⱼ), i < j | 1/2 | 6 | 0 |

El cuarteto de R8393 con eje Y = −(1,1,1,0)/3 usa las diferencias de color y la última fila. Sus seis operadores que intercambian leptón y color desaparecen. Los seis de color y sus dos Cartan sobreviven a nivel tres por suma de las tres copias. Los pesos restringidos se separan en tres con carga 1/6 y uno con −1/2. Esto demuestra el doble reparto para el marco y el cuarteto elegidos. El grupo completo de este triple bloque pasa de 28 a 16 generadores, SU(4) × U(1) en el álgebra, porque la fila de 1/3 completa **otro** cuarteto. No se ha proyectado un espectro de fermiones. La misma g admite dos cuartetos rotos y uno intacto. Además las partes de órdenes dos y tres son separables por potencias. Su coexistencia no fuerza su elección mutua.

## 3. Al convertir K en plano exterior

Fijo ahora la receta de cuatro dimensiones de [front-a-7](front-a-7.md). Tomo L = N ∩ K perpendicular. En E₈ construido pegando dos D₄ por clases iguales, el perpendicular de la copia de K es R = A₂ ⊕ D₄. En efecto el primer bloque perpendicular tiene cuarta coordenada cero y suma cero, luego pertenece a D₄ y fuerza clase trivial en el segundo. Pego L y R con signo opuesto por la identificación de discriminantes inducida por K. Las proyecciones de la red completa Γ son L* y R* porque K es primitivo en ambos padres. En R tomo los Coxeter de A₂ y D₄, sin vectores fijos, de ángulos 1/3, 1/6 y 1/2. Actúan trivialmente en el discriminante por ser reflexiones de raíces compuestas. B también, por fijar K punto a punto en N.

Sea U el giro lineal conjunto. El levantamiento estándar, trivial en momentos fijos, tiene sexta potencia uno. Para verlo, el producto en el álgebra de grupo de los seis operadores de momentos p, Up, …, U⁵p tiene momento fijo. Girarlo cíclicamente introduce el signo de conmutación (−1) elevado a p·(Up+…+U⁵p), de modo que la sexta potencia sobre p vale ese signo. Los términos emparejados son pares en conjunto. U³ solo cambia el signo del factor D₄ derecho. Por tanto p·U³p = p² + 2|p_D₄|² es par, ya que las cuatro clases de D₄* tienen norma cuadrada entera. En los espinores derechos seis vueltas dan también +1 por la paridad de 1+2+3.

Al proyectar V perpendicularmente a K se pierde W' entero como bloque. Llamo Vₗ al resultado. Basta un momento del padre para decidir el orden:

    p = (e₄,e₄,e₄,e₄,0,0) ∈ N,    clases (1,1,1,1,0,0).
    6V·p = −4,    6Vₗ·pₗ = −3/2.

La proyección pₗ está en L* y tiene compañero derecho en Γ. La sexta potencia es −1 sobre este operador de momento. Como 12Vₗ pertenece a L, el orden sube a doce. Es un fallo previo al cálculo de masas o de la invariancia modular. El testigo pertenece a la red de operadores antes de proyectar, sin afirmar que sea una partícula observable.

## 4. Por qué cambiar fases no lo arregla aquí

Para este U cualquier carácter equivale por conjugación a uno en el espacio fijo, retirando la parte en la imagen de 1−U. En la izquierda solo queda (0,v,C²v,Cv,0,0) y a la derecha nada. El cierre a seis exige que seis veces ese vector esté en L, por dualidad con L*. Ninguna palabra no nula del código tiene soporte en tres posiciones. Luego a = 6v pertenece a D₄.

Para retener los seis operadores de raíz de color se necesita que 3v·(eᵢ−eⱼ) sea entero. Así a₁, a₂ y a₃ tienen la misma paridad. Su suma con a₄ es par, luego a₄ tiene también esa paridad. Ahora 3v·r es entero para **toda** raíz. Vuelven los 28 generadores del bloque cíclico. No hay elección de fases de orden compatible que separe ese leptón manteniendo ese color bajo estas hipótesis.

El problema concreto es transportar la clase de pegado que aportaba la cuarta componente. El siguiente paso es permitir otra acción lineal en los bloques auxiliares o en la derecha que suministre el signo sin desplazar el espacio exterior. La energía de vacío y el primer nivel físico quedan pendientes para una construcción que cierre. Aquí 1/6 y 1/3 son fases de raíces, no costes de excitación.
