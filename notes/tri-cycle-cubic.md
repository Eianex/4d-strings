# R2303 · ¿Qué puede hacer el acoplamiento mixto del modelo de tres familias?

**Comprobado por código con enteros** para los caracteres restringidos y el filtro de
cargas. **Argumento algebraico condicional** para las masas. Seguimiento de
[R2244–R2246](https://github.com/Eianex/4d-strings/blob/03266bcb6f4f22532c59078c35e9ba34ebd2b6f7/notes/front-a-29.md).
Tomamos como entrada su espectro de helicidad positiva. Los datos no resuelven
dos de las seis direcciones visibles de Cartan. Comprobamos una extensión
consistente con esas cargas, sin afirmar unicidad ni amplitudes.

## Cómo reproducir la entrada

Ejecutar con el entorno del modelo A29 en la revisión enlazada. La salida
es el contenido de `tests/data/tri_cycle_charges.json`. El orden de cada fila
es sector, seis cargas, tres momentos internos derechos, energía de momento
izquierda y multiplicidad. Las cargas, momentos y energía se multiplican
por seis. Las dos primeras cargas son las ocultas resueltas.

```python
import json
from fractions import Fraction
from strings4d import front_a29 as model, front_a3 as engine

def scale(x):
    assert 6*x == int(6*x)
    return int(6*x)

rows = sorted([k, list(map(scale, q)), list(map(scale, r[1:])), scale(p), int(n)]
              for k, sector in engine.spectrum(model.inner_model()).items()
              for (q, r, p), n in sector.items() if r[0] == Fraction(1, 2))
print('[\n' + ',\n'.join('  ' + json.dumps(row) for row in rows) + '\n]')
```

El control rápido usa la copia de las 176 filas. No reconstruye la red.
La cuenta preliminar sobre los doce puntos de R2127 se documentó por
separado en [#606](https://github.com/Eianex/4d-strings/issues/606#issuecomment-7838962150).

## Reconstrucción por sumas de pesos

Extraemos del sector cinco seis pesos distintos de suma cero. Los llamamos
F. Aparecen seis veces con cada signo de la segunda carga oculta. D designa
los dos pesos opuestos del doblete, observados en el sector tres.
Para construir el carácter de la potencia exterior de orden p sumamos
p pesos distintos de F sin ordenar. La conjugación invierte el signo.
El producto de dos caracteres suma los pesos de todas las parejas, con
sus multiplicidades. Así se comprueban las siguientes igualdades completas
en las cuatro coordenadas visibles disponibles.

* Sector dos. Tres copias de la segunda potencia exterior conjugada de F.
* Sector cuatro. Tres copias del producto del conjugado de F por D.
* Sin giro y con las dos cargas ocultas nulas. El primer plano da la tercera
  potencia exterior de F por D, de dimensión 20 × 2 = 40. El tercero da
  lo mismo más cuatro pesos cero. El segundo reproduce los dos adjuntos,
  de dimensiones 35 y 3. Cuatro pesos cero adicionales acompañan al
  carácter de los adjuntos en el bloque de los gauginos.

La lectura de este último bloque usa las diferencias ordenadas entre
pesos de F, quitando un cero para la parte sin traza y añadiendo los
pesos del triplete. Los pesos cero proyectados no identifican singletes.

## Qué triples pasan

En unidades de un sexto, la primera carga oculta de los sectores dos,
cuatro y cinco vale −4, +4 y −1. Por tanto los triples (2,2,2) y (2,5,5)
suman −12 y −6. La conservación es exacta, no módulo seis. Dos campos
del sector dos requieren otro del dos por el giro. Eso impide su Yukawa
cúbico directo en el punto sin romper.

Para (2,4,0) la suma de momentos internos fermiónicos es (−3,−3,−3)
en sextos con el tercer plano. El filtro de carga da 120 triples de
filas y **111 triples de cargas distintos**. La diferencia se debe al peso
cero con dos energías izquierdas. Para reconstruir índices completos
tomamos un tensor antisimétrico con dos índices inferiores, un vector con
un índice inferior y un tensor antisimétrico con tres índices superiores.
Se contraen los tres índices distintos y los dos dobletes mediante la
forma alternante. Las 15 parejas iniciales admiten cuatro elecciones del
tercer índice y dos orientaciones del doblete. Son 120 asignaciones de
índices antes de multiplicidades familiares. Este segundo 120 tiene
otro origen. Al proyectar, 104 triples tienen una preimagen, seis tienen
dos y uno tiene cuatro. Cubren exactamente los 111 triples.

Al reservar el sexto índice para la reducción a SU(5), 60 asignaciones
no lo usan e incluyen el canal de dos decenas conjugadas con un Higgs
en una cinco conjugada. En 20 el vector lleva el sexto índice y su
valor de vacío puede emparejar decenas. En 40 lo lleva el tensor de
dos índices. Son componentes de una contracción, no 120 constantes
independientes. El correlador de cuerda aún no se ha calculado.

## Una restricción si el canal actúa solo

Supongamos que los modos ligeros de las decenas se separan en dos
grupos según procedan del sector dos o del tensor de tres índices.
Supongamos también que la normalización cinética respeta esa separación
y que la proyección es común para ambos componentes de cada decena.
Si solo contribuye el canal mixto, la matriz simétrica de Yukawa tiene
bloques diagonales nulos y bloques cruzados B y su traspuesta. Al
multiplicar por la adjunta se obtienen dos bloques, B B† y Bᵀ B*.
Sus autovalores positivos coinciden, incluso para B rectangular complejo,
por la descomposición en valores singulares. Cada masa no nula aparece
por parejas en esta aproximación.

El ejemplo exacto de la prueba usa una matriz de masa de rango dos que
deja una combinación de las tres decenas iniciales. Con otras dos ligeras
el espectro de cuadrados es 4, 4 y 0 en unidades arbitrarias. Si el Higgs
se alinea con las direcciones que dan masa, también puede anularse el
canal. Es un control algebraico, no una predicción de masas.

**Siguiente prueba.** Incluir los dos bloques de dimensión 40 y el adjunto
del plano dos en la misma matriz. Comprobar el cúbico sin giro de los tres
planos y el rango tras dar valor al adjunto. La mezcla de sectores, la
separación de componentes y otros operadores pueden invalidar la hipótesis
de bloques cruzados. Falta imponer planitud y determinar el Higgs ligero.
