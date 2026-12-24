# Giro Z6-I con dos bloques E₆ intercambiados, a niveles (2,1) y (1,2): ¿tres familias con N = 1, y dan las fuerzas?

Tarea `z6i-levels`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `z6i-class` 0f86e1c9 (redes y clases de h)
y de `local-sixa-exchange` 20389f5b (regla del índice). Identificadores propuestos: R6450 a R6469.

## Criterio de aceptación (escrito y subido antes de calcular)

«Nivel» es el k de 1/α_a = k_a/α. «Neto» es copias menos anticopias. h es el desplazamiento que acompaña al giro.

**0. Conjunto.** Las 46 redes invariantes I′ de `e6_z6i_class.json` y todas sus clases de h (81 974), con el giro derecho
(1/6, 1/6, −1/3). No se rehace la lista. Color SU(3) y débil SU(2) son raíces sin romper del sector sin torcer o del
desplazamiento extra, con cargas en el Cartan de rango 14: raíces de norma 2 para nivel 1 y de norma 1 para nivel 2.
Si no cabe en tiempo, se recorre primero una clase de cada ocho (índice ≡ 0 mod 8 en el orden de `h_classes`) en todas
las redes, y el resultado se llama muestra.

**1. Álgebras.** Antes de recorrer h se da la lista de redes cuyas raíces contienen A2 de nivel k₃ perpendicular a A1 de
nivel k₂. Las demás quedan fuera por este argumento, no por el recorrido.

**2. Filtro sin hipercarga.** Un modelo pasa si algún par color × débil, uno por órbita del grupo de Weyl sin romper,
tiene de contenido neto exactamente 3 (3,2) y 6 (3̄,1), y nada más con color. Esto no supone ninguna hipercarga, así que
vale para todas, también con cargas fraccionarias en parejas. Es necesario para tres familias.

**3. Hipercarga.** En cada acierto: primero todos los F de I′ con F·h entero y F² = 4 (se deduce la condición en el
informe); después cualquier otra Y del Cartan con contenido neto exacto de tres familias, aunque haya cargas
fraccionarias en parejas, que se declaran como tales. Se da k_Y.

**4. Un acierto cuenta como modelo** si, además: el motor modular exacto da el mismo espectro que el índice, N = 1, cero
taquiones y Green–Schwarz exacto; se cuentan todos los bosones gauge (14 + cargados + neutros, en los doce sectores) y se
identifican los que sobren; y, si color o débil están dentro de un grupo mayor, los vevs de todos los escalares neutros
bajo el Modelo Estándar dejan solo SU(3) × SU(2) × U(1)_Y con carga. Si no, se cuenta aparte como «sin romper».

**5. Fuerzas.** Un lazo, espectro ligero real, una masa libre por tipo de extra entre 1 TeV y M_s, compañeras
supersimétricas con una masa libre por tipo entre 1 TeV y 10¹² GeV, umbrales de cuerda nulos. Datos en M_Z:
1/α₃ = 1/0,118; 1/α = 127,95; sen²θ = 0,2312. M_s = 5,27·10¹⁷ GeV · g_st, 1/α_st ≥ 1. El error es el mayor
|1/α_i(M_s) − k_i/α_st|.
- **Pasa** si el error es ≤ 0,5. **Cae** si es > 1,5. Entre medias: «depende de los umbrales», que es la tolerancia que
  les doy (1,0 en alguna 1/α; en S5c, la diferencia entre fuerzas es unas diez veces menor).
- Se da en dos versiones: A, solo lo anterior; C, con tripletes de color de carga normal ≥ 10¹⁶ GeV (protón) y cargas
  fraccionarias ≥ 10¹² GeV. El veredicto es el de A; superviviente limpio es el que pasa C.
- Dos métodos: programa lineal y caras del poliedro alcanzable.

**6. Vacío.** Solo se enuncia la primera pregunta para los supervivientes. No se resuelve ninguno.

**7. Resultado negativo.** Si ningún modelo pasa el filtro 2, se dice sobre qué conjunto y se contrasta el índice con el
motor exacto en una muestra de modelos a estos niveles. La paridad de Q se da como observación sobre el conjunto.

**Ampliación (24 de diciembre, escrita y subida antes de calcularla).** Tras ver la muestra de una clase de cada cuatro
(ningún acierto), añado los otros proveedores de estos niveles que tiene la clase: la diagonal de dos factores de nivel 1.
- (1,2)′: color SU(3)₁ y débil = diagonal de SU(2)₁ × SU(2)₁.
- (2,1)′: color = diagonal de SU(3)₁ × SU(3)₁ y débil SU(2)₁.
El filtro 2 es el mismo, sobre las cargas de la diagonal. Un acierto necesita además un escalar sin masa bifundamental,
neutro bajo el Modelo Estándar, que rompa a la diagonal (punto 4). El resto del criterio no cambia.
