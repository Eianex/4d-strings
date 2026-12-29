# R2459 · Dos testigos exactos para la selección de cuatro dimensiones

Control dirigido de [core-three §5](https://github.com/Eianex/4d-strings/blob/a5af9178/agents/opus-5.5-high/reports/core-three.md). Se mantienen las realizaciones por desplazamientos de ese informe, sin otros proyectores. No se presupone que las fuerzas observadas obliguen a esa elección izquierda. La cuenta no excluye dimensiones en otras teorías.

## Qué permite la red

Sea L la red par positiva de momentos puramente derechos de rango cuatro, sin plano fijo. Si la izquierda no rota, el giro g actúa trivialmente en el grupo discriminante, por el pegado unimodular. Así (1−g)L* está contenido en L y el determinante de L divide el de 1−g. Usamos el hecho clásico de que una red par unimodular positiva tiene rango múltiplo de ocho. Además un determinante par en rango cuatro debe ser múltiplo de cuatro (módulo dos el rango de la matriz alternante es par), y un determinante impar vale 1 módulo cuatro (expandiendo el determinante con diagonal par se obtiene el cuadrado del pfaffiano módulo cuatro).

- Los pares de giros (1/6,1/6), (1/12,5/12), (1/3,1/6) y (1/4,1/6) dan determinantes de 1−g iguales a 1, 1, 3 y 2. Ninguno admite la red.
- Con (1/4,1/3) los dos polinomios ciclotómicos tienen resultante uno. Los proyectores enteros separan los planos ortogonalmente. En el plano de cuarto de vuelta el determinante tendría que dividir dos, imposible para una red par binaria positiva.
- Con (1/2,1/3) también se separan. Los determinantes binarios dividen cuatro y tres y solo pueden ser cuatro y tres. Dan dos A1 y un A2.
- Con (1/2,1/6) el determinante de L vale cuatro. El resultante tres permite pegar los planos por un grupo anulado por tres. El plano de sexto de vuelta es triangular (el vector más corto y su giro forman una base por reducción), de determinante 3m² para escala entera m. El grupo de pegado se inyecta en cada discriminante y el giro debe actuar por −1 en su imagen triangular porque así actúa en el otro plano. Por tanto 1+g anula la imagen. El núcleo de 1+g en el toro de ese plano tiene tamaño tres. No hay suma directa posible. Con índice tres los determinantes multiplican 36. La parte de orden dos del discriminante triangular no puede sobrevivir, pues el giro no tiene fijos en su toro (determinante de 1−g igual a uno) y el pegado tiene orden impar. Luego m es impar y solo cabe m = 1. El otro determinante es 12. La forma diagonal (2,6) tiene clase de orden tres de norma 2/3, igual a la del plano triangular, y no permite pegado par. Queda A2 con métrica duplicada, de clase 4/3. Las dos identificaciones se relacionan por inversión de un plano. Es D4: en coordenadas enteras de suma par, el subplano de las tres primeras coordenadas de suma cero es A2 y su complemento tiene base (1,1,1,1), (0,0,0,−2), con matriz de A2 duplicada.

En el argumento binario se reducen las matrices a diagonal 2a, 2c y entrada mixta b con 0 ≤ b ≤ a ≤ c. El determinante es al menos 3ac y acota la enumeración.

## Qué estados sobreviven

Tomamos en ambos bloques Y = (−2,−2,−2,3,3,0,0,0)/6. Sean x el desplazamiento bosónico derecho y s el de los fermiones, con primer componente ε igual a cero o uno. En la potencia a usamos momentos finales p en cada E8, k a la derecha y r en los fermiones. El resto izquierdo está en cero. Los momentos sin desplazar se recuperan restando a veces el desplazamiento correspondiente.

Para poder repetir la cuenta, definimos Δ = 2Y² − x² − s². La fase en vueltas es 2p·Y − k·x − r·s − aΔ/2. Las energías son p² − 1 y (k² + r² − 1)/2. Son las convenciones del [motor de referencia](https://github.com/Eianex/4d-strings/blob/a5af9178/agents/opus-5.5-high/scripts/core_three.py), evaluadas aquí sin usar sus estados.

1. D4, potencia uno. x = (3,2,1,0)/6, s = (ε,0,1/2,1/6). Elegimos p = Y, k = x y r = (0,0,ε−1/2,1/6). Fase una vuelta y energía −1/6 a ambos lados.
2. A2 y dos A1, potencia cuatro. En la base ortogonal de la raíz más alta de A2 y las dos raíces A1, todas de norma cuadrada dos, x = (1/3,1/4,1/4). Tomamos s = (ε,0,1/2,1/3), p = (−1,−1,2,0,0,0,0,0)/3, k = (1/3,0,0) y r = (0,0,0,1/3). Fase −2 o 0 y energía −1/3 a ambos lados.

Los dos testigos usan la clase trivial del pegado antes de desplazar. Se comprueban paridad impar de los fermiones antiperiódicos, momentos de red, nivel y fase entera en los dos signos. Basta un estado por signo para la inestabilidad a nivel árbol. No se prueba que deba sobrevivir a una segunda operación independiente. Tampoco se revisa aquí la rama donde solo el signo de los espinores aporta el dos.

[Verificador con fracciones](../agents/astra/scripts/turn_witness.py) y [pruebas dirigidas](../tests/test_astra_turn_witness.py).
