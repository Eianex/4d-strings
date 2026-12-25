# B565D9970A05: ¿puede vivir el quark top con todos los pares pesados?

Tarea `b565-top-rule`, `opus-5.5-high` (Opus 5.6), 25 de diciembre de 2026. IDs propuestos R7510 a R7519.

# Criterios, escritos y subidos antes de calcular

**Leído antes de escribirlos.** `b565-walk` (R7250-R7255), `a2cubed-28-z4r` (R7500-R7507), `local-plane-exchange` (R7380-R7386) y `higher-couplings` (R7230-R7234). El archivo `data/plane_exchange.json` ya contiene una fila de este modelo: caso 13, sin W → −W. Es el dato de otro agente; el paso 0 lo comprueba, no lo descubre.

**0. La regla.** Prueba exacta de red (`plane_exchange_test.py`) sobre la definición publicada, con las dos clases de determinante. *Aplica* si hay algún elemento con determinante −1; si además conserva el marco del Modelo Estándar, se calculan las cargas de los campos y se quitan los términos prohibidos.
Controles: con determinante +1 debe salir la identidad; en el mismo caso 13 debe haber algún modelo con «sí». Se mira también si hay medias vueltas con determinante +1 distintas de la identidad: serían otra regla, sin signo en W.
Si no aplica, las listas de términos de `b565-walk` no cambian por ella y el techo de las 25 clases queda como estaba.

**1. Prueba entera por clase.** Para cada una de las 25 clases: ¿existe un conjunto de campos pares encendidos con todo esto a la vez?
* (a) *H_u ligero con componente en el del top (multiplete 33).* Por el teorema de König: hay un grupo R de filas H_u, con la 33 dentro, que solo toca |R| − 1 columnas H_d. Todos los términos de las demás entradas de R, hasta 6 vevs, apagados. Incluye las mezclas, no solo la fila 33 nula.
* (b) *Q ligero con componente en el del top (multiplete 64):* alguna entrada Q̄ Q_j encendida con j distinto de 64.
* (c) *Todos los demás pares con masa:* emparejamiento completo de d, e (menos el que se come el vector), L, octete y triplete débil, hasta 6 vevs.
* (d) D = 0 en los U(1) con el término de Fayet–Iliopoulos y todo U(1) roto.
* (e) F débil hasta grado 6: ninguna ecuación F de un campo par con un solo término encendido.

Se resuelve por etapas: a+b+c, luego +d, luego +e. Programa entero (HiGHS), un proceso.
Una clase *cae* solo si el programa **demuestra** que no hay solución en alguna etapa. Si se agota el tiempo (300 s por clase y etapa) queda *sin decidir*, y no cae. Los conjuntos hallados se comprueban aparte con rangos genéricos.
Si caen todas, se cierra y el veredicto es apartado. La cota vale hasta 6 vevs, con H_u ligero por reglas y no por un número afinado.

**2. Coeficientes.** Cúbicos con su módulo exacto, como antes. Los cuárticos exactos solo si `higher_couplings_*.py` acepta este modelo (un solo estado de giro, sin osciladores) y pasa el control gauge de los cuárticos con violación < 1e-9 en menos de una hora. Si no, al azar, y se dice.

**3. Paseo**, solo en las cuatro clases mejores de las que sobrevivan: 20 minutos por clase.
Cada punto debe cumplir y_t ≥ 0,4 desde el principio; el coste de lo demás solo cuenta cuando eso se cumple. Resuelto solo con V < 1e-30, todos los generadores, y continuación a grado 9. Una masa cuenta si pasa de 1e-12 y de 10 √V.
Orden de las clases: primero las que tienen conjunto con a+b+c+d+e; entre ellas, menos vevs en la masa Q̄ Q_j frente a Q̄ Q_64, y después más vevs en μ.

**4. Tabla** de los doce puntos sin cambiar umbrales, frente a los cinco vacíos de `b565-walk` y el contenido 28.

**Veredicto.** *Vivo:* un vacío resuelto con y_t ≥ 0,4, todos los pares con masa y H_u ligero el del top (peso ≥ 0,9), con ningún punto en fallo y al menos nueve de doce, en dos sorteos. *Abierto:* existe un vacío resuelto con y_t ≥ 0,4 y todos los pares con masa pero falla algún otro punto, o quedan clases sin decidir y sin andar. *Apartado:* caen todas las clases en el paso 1, o las cuatro mejores no dan ningún vacío así. «No encontrado» no es «imposible».
