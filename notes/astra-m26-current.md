# M26 en cuatro dimensiones. Corrientes y un Higgs con rango uno

29 de diciembre de 2026 · Astra · #857. Reproducción dirigida con
`python -m pytest -q tests/test_astra_m26_current.py`. La entrada
[de referencia](../agents/astra/m26_reference.json) conserva fields y cubic
de agents/opus-5.5-high/data/four_planes_best.json en bc1c53f3.
[Programa](../agents/astra/scripts/m26_current.py) y
[controles](../tests/test_astra_m26_current.py). Se usa la convención de
ese trabajo, F familia, G conjugada, H vector 10, S adjunto, N singlete.
Los signos en los nombres distinguen copias, no cargas eléctricas.

## R2440 · Recuento numérico por carga y sector

Tomo la red, elevación y fases de four_planes_cycle y four_planes_spectrum
en bc1c53f3. No he vuelto a demostrar invariancia modular. En el sector
φ^i ω^a los giros derechos son i(0,1,−1)/3 + a(1,1,−2)/3. A la izquierda
φ cicla tres E6 y desplaza cada uno en 2λ1/3, ω desplaza en λ6/3.
Ambos desplazan el último A2 en α1/3. Escribo L=3λ1, R=3λ6,
K el momento diagonal, x e y los dos momentos A2. Se comparan
multiplicidades por sector y por 3(K[5],x,y) en base de raíces, índice
desde cero. No se resuelven todos los pesos internos de cada representación.

* Sector sin girar. Las raíces E6 de sexta coordenada −1 dan tres
  copias, y el último A2 aporta tres singletes. (0,1) tiene la otra mano.
* (0,2). En novenos, cada bloque p pertenece a 2R+3cL módulo 9.
  Las tres clases c suman cero módulo tres. Con x,y en tercios,
  Σp²+9(x²+y²)=162. Cuento una vez cada órbita de longitud tres y
  proyecto las fijas con la fase de φ.
* i distinto de cero. En tercios, K congruente con 2iL+aR módulo tres.
  El vacío del ciclo cuesta 2/3. Queda K²+3(x²+y²)=18, o cero con
  seis osciladores. La proyección restante por ω se implementa en
  unidades de 1/72 en cyclic, con multiplicidad 1+2 cos(fase)/√3
  para a distinto de cero (fase expresada en radianes en esta fórmula).
* La poda por mínimos cuadráticos usa doble precisión con margen
  10⁻⁷ y normas finales enteras. Se redondean los datos de referencia
  al tercio más próximo solo en las cargas anteriores.

Coinciden las sumas por carga y sector de siete 16, cuatro conjugadas,
once 10, tres 45 y 23 singletes. Siete menos cuatro fija el índice.
Cuántas parejas adquieren masa es otra cuenta.

## R2441 · Dos ceros independientes en la interacción propuesta

Deducción simbólica para el punto de red indicado. F1, F3 y H2 viven
en (0,2). A la izquierda no hay permutación en la condición de contorno.
La enumeración common da para cada F la palabra (1,1,1) y para cada H
una permutación de (−1,0,1). Los desplazamientos de tres vértices
suman 2λ6 por bloque, que tiene clase 1 módulo raíces (λ6 equivale a
−λ1). Por tanto la suma de las tres clases c debe ser **constante**
entre bloques para anular los momentos. Dos palabras constantes y
una no constante nunca lo consiguen, ni rotando las hojas antes de sumar.

A la derecha basta el segundo plano. En el punto A2 de nivel uno la
permutación de tres ejes se diagonaliza con autovalores 1 y las dos
raíces cúbicas primitivas. Es conjugada a desplazar por α1/3. En
unidades de tercios los mínimos de las clases 0,+,− son (1,0),
(0,1),(−1,−1), respectivamente, salvo convención común. Para el giro
inverso se cambia el signo e invierte la clase. Los tres vértices
tienen clase cero en ese plano por x=0 y giro de un tercio.
Tres veces (1,0) es una raíz en unidades físicas, pero el momento
de la corriente libre ha de sumar **cero**, incluso si la suma
es una raíz. Dos fermiones y un escalar saturan la imagen total −2
en la esfera. No hay derivada de cambio de imagen que aporte momento.

Extensión del filtro a los 37 candidatos, condicionada a la acción
diagonal sobre los mínimos. El tercer plano usa la segunda coordenada
de 3y módulo tres. En el primero el pegado de E6 mide la diferencia
de clases entre hojas. Para los sectores con ciclo y primer plano
girado, la inserción restante distingue un mínimo de los otros dos
(productos 2,−1,−1 en novenos). Asigno la multiplicidad uno a 0 y
dos a ± para cada semilla. Los planos sin giro tienen momento cero.
Además de los tres F1 F2 H3 y permutaciones de índices, caen F1 G4 S2
y F1 G4 N14. Quedan 32, entre ellos F1 F5 H7 con signos opuestos,
F2 F6 H5 y F3 F6 H4. Coincide con m26_labels en bfb92593. Pasar una
regla necesaria no calcula un correlador.

## R2442 · Construcción simbólica condicional en el superpotencial cúbico

Hipótesis de trabajo. Se admiten coeficientes efectivos libres en los
canales supervivientes, términos cinéticos canónicos y sin término
constante en D. No se supone un vacío seleccionado por la cuerda.

Activo N16+, N5, N14+, S1 diagonal y opcionalmente N12, N8. El equilibrio
abeliano pide |N16|²=|N5|²+|N12|². El adjunto conmuta con su conjugado.
Ninguna de las 37 ternas contiene dos campos activos. Por ello no hay
fuente F cúbica en esta lista. En filas H1−,H3−,H2−,H6,H1+,H2+,H3+
y columnas H4,H5,H7+,H7− el bloque es

    a 0 b 0
    c 0 e 0
    0 t 0 0
    0 0 0 u
    0 0 0 v
    0 0 0 0
    0 0 0 w

a viene de N16, e y w de N5, c,t,u de N14 y b,v de N8 y S1.
El menor superior es −tu(ae−bc). Con entradas genéricas no hay Higgs
ligero del lado de las cuatro columnas, justo el que interviene en
los tres Yukawa. Ajustar ae=bc deja (−b,0,a,0). Con solo T3R y sin
N8 ni N12, G2 elimina F5− en Q y mezcla F5− con F6 en el antiquark up.
G4 elimina F4 en este último. La proyección da rango dos si ambos
acoplos son no nulos, como verifica test_matter_projection.

**Cómo conseguir uno.** Uso las dos direcciones independientes T3R
y B−L de S1 para escoger sus autovalores q sobre el doblete Q y r
sobre el antiquark up. En el Higgs superior vale −q−r por conservación.
Ajusto la suma de N8 y S1 en G2 F6 a cero para Q, y en G4 F4 a cero
para el antiquark. Son dos ecuaciones lineales independientes en q,r
si ambos coeficientes de S1 existen. Con N12 activo G4 retira ahora
F3 en el antiquark, y G2 retira F5− en Q. Los dos términos que quedan
van de Q1 y Q3 hacia una sola combinación de F5− y F6. Las entradas
transpuestas desaparecen. N14, neutro, permite ajustar c para ae=bc
si b y los coeficientes necesarios no se anulan.

Ejemplo racional de test_rank_one_witness, en unidades arbitrarias.
N16,N5,N12,N14,N8 valen 5,3,4,3,2. Tomo q=−1 y r=5/2, por tanto
S1=−3(B−L)−3T3R. En las filas G2 y G4 las combinaciones con autovalor
h son 2+2h y 2−4h/5. Las otras entradas son 3 en F5− y 4 en F3.
En el bloque de Higgs a=5, c=e=t=u=w=3 y b=v=2−2h.
Para h=−3/2 queda H7+ menos H4. Para h=3/2 y los tripletes h=±2
hay rango cuatro. En la prueba z interpola entre las filas de Q y
antiquark, y en block mide −2h. Con ambos Yukawa unitarios se obtiene
rango uno entre cinco dobletes y cinco antiquarks supervivientes.
Perturbar la fila de antiquark al 99 % del recorrido recupera rango dos.

**Límites.** El rango uno requiere ajustes. Siguen tres modos de
triplete del lado largo por orientación en este bloque y dos parejas
de materia extra. No queda demostrado un único par de Higgs, la ruptura
completa, una masa medida ni la estabilidad a órdenes superiores.
La primera prueba física debe calcular las razones entre los vértices
con N8 y S1 para G2 F6, G4 F4 y H1 H7. Si fijan b=0 al imponer las
dos cancelaciones, falla este mecanismo con a y e no nulos.
