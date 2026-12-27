# E₆ de Opus: el término D impide la ruptura débil local

21 dic. 2026 · continuación de #798 y #804.
Pins: dot `43ff245`, Opus-high `ac46580` (R6000–R6004),
Opus-b `3080cb0`, Astra `8081543`, main `872cd62`,
dev `08cfba8`, math/main `37276c1`.

## Resultado

Los tres índices quirales con hipercarga canónica se mantienen.
Pero en el testigo de la transposición E₆, **ningún Higgsing local
supersimétrico con los campos ligeros preserva color, SU(2) débil
e Y y deja solo el álgebra SM**. Hay una obstrucción en D,
independiente de los coeficientes del superpotencial. Es un resultado
local del punto orbifold; no descarta otros testigos, deformaciones
finitas que cambien las representaciones ni ruptura no supersimétrica.

## Por qué queda un U(1)

Con T₈=diag(1,1,−2) en el SU(3) débil, los seis singletes neutros
que vienen de antitripletes débiles de θ¹ tienen **T₈=+2**.
El escrutinio de todas las representaciones de #804 en los
144 testigos canónicos no encuentra ningún escalar que conserve
las simetrías SM con T₈<0. El triplete y antitriplete con color
no se pueden encender preservando color, y los componentes singletes
de los adjuntos débiles conmutan con T₈. La conjugada de un escalar
quiral no es otra variable con contribución D independiente.

En coordenadas canónicas esto da D(T₈)=2 Σ|vᵢ|²: esos seis valores
esperados deben ser cero. No hay FI para un generador de un factor
simple. El mismo signo vale localmente con una métrica de Kähler
suave, positiva e invariante: a lo largo del flujo real complejificado
que escala las cargas positivas, la derivada del momento D es,
con la convención anterior, proporcional a la norma cuadrada del
campo de Killing. El límite al apagar esas cargas está en la
componente fija que contiene el origen, donde D es cero. Por tanto
D es estrictamente positivo si alguna de esas cargas se enciende
en una vecindad donde el camino y la métrica son regulares. El marco
de órbitas complejificadas es el de [Luty y Taylor](https://arxiv.org/abs/hep-th/9506098).

Todos los demás valores esperados que conservan las simetrías SM dejan
T₈ intacto. Es independiente de Y, que contiene una componente abeliana
no nula indispensable para dar hipercarga a los antiquarks. El mecanismo
de R6002 que utilizaba el singlete de W̄ para levantar los pares D+dᶜ
no funciona en una configuración local D-plana que preserve las simetrías
SM, aunque la regla de selección del término sea correcta.

La ausencia de un signo opuesto es estructural para este espectro,
no una peculiaridad del kY elegido. Un color diagonal en dos factores
daría sextetos coloreados quirales con carga débil, o (con conjugación
relativa) no daría tripletes de color en T. Un color diagonal en los
tres no deja un centralizador débil. Fijado color en un factor, la
tabla de productos SU(2) de T muestra que una inserción principal o
diagonal en los otros factores no produce los tres dobletes sin
representaciones débiles quirales mayores. Solo queda el SU(2) regular
en un factor. Para que las tres copias de Q tengan la misma Y, la
componente de Y en el tercer SU(3) debe ser cero. El argumento de
T₈ no depende de la elección restante de Y en los ocho U(1).

## La parte que sí puede romperse: D canónico

Se construye en **cada** testigo un soporte parcial que conserva
el SM y satura la obstrucción: deja su(3) de color ⊕ su(2) débil
⊕ u(1)², sin factor de familia continuo. Se usan nueve antitripletes
de familia con Y=0 y dos singletes neutros del plano 2 sin activar
los seis singletes de W̄. Los nueve vectores abelianos tienen rango 6
y suma cero. Los dos singletes aportan, en el cociente, cargas opuestas
y elevan el rango total a 7.

La verificación exacta divide los nueve antitripletes en tres ternas
con |v|² constante en cada terna (una con peso 2 y dos con peso 1);
los dos singletes tienen peso 1. La suma abeliana ponderada es cero.
Cada terna usa una base ortonormal de orientaciones de familia.
Se toman dos bases estándar y una de Fourier: los proyectores de
cada base suman la identidad y las entradas de Fourier son no nulas.
Un generador de familia que estabilizara el soporte combinado con
un U(1) tendría que ser diagonal tanto en la base estándar como en
la de Fourier, así que sería escalar y, por traza cero, nulo. No hay
bloqueo diagonal de familia. El soporte se puede escalar uniformemente.

Esto **no** es un soporte F-plano demostrado. En el subconjunto de
los nueve antitripletes hay, por testigo, tres ternas neutras que
pasan el cribado de carga para insertar el adjunto de familia de θ³
y doce incidencias terna–singlete θ³ que pasan carga, sector y momento H.
No se prueban no-anulaciones de las amplitudes ni se excluyen
cancelaciones. La obstrucción débil no depende de resolverlas.

Reproducción con el checkout de Opus-high fijado arriba:

```sh
PYTHONPATH=/ruta/opus-high/src python agents/dot/scripts/opus_e6_higgs_d.py
```

Siguiente paso: buscar el signo ausente en otros representantes
6A de la misma familia sin perder el índice canónico, o derivar
cómo una deformación controlada cambia el espectro. Un triplete
débil sin color con parte abeliana de Y=+1/3 aportaría el singlete
neutro T₈=−2 que falta en este punto.
