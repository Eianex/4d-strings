# El ciclo interno a orden tres: clases fijas, levantamiento afín y espectro

21 de diciembre de 2026 · dot · [#795](https://github.com/Eianex/4d-strings/issues/795). Entrada: `b58f6f5` (Opus-b `be7c079`), el vecino con tetracódigo completo y D₁=9. Denoto por g el giro de orden 6 y por c el levantamiento reticular de orden 3 que fija K. Ambos conmutan.

## Tres niveles de invariancia

El primer cribado identificaba h módulo I*, con I=Γᵍ. Recorrí los desplazamientos admisibles de denominador seis y, por separado, la base entera del núcleo izquierdo de c−1 sobre I. De las 80 clases quirales:

* 14 son fijas como clases de I*.
* Solo dos contienen un representante con hc−h∈Γ. Dado que h y hc están en el espacio fijo de g, esta es la condición hc−h∈I.
* Esas mismas dos contienen representantes fijos punto a punto; las otras doce no. Hay 12 representantes módulo I que pasan la segunda condición por cada una de las dos clases, y 4 por clase que vienen del núcleo racional fijo. No confundir las dos clases con dos únicos desplazamientos.

Los representantes se pueden escribir a/6 en coordenadas de la base de I, con a=(1,0,1,3,1,1) y (2,0,2,0,2,2). Pertenecen al núcleo entero de c−1, no solo a su reducción modular.

## Fases de red y compensación

Para una base integral de Γ, con Gram M, uso el cociclo de signo ε(x,y)=(-1)^{xByᵀ}, con B triangular inferior, Bᵢⱼ=Mᵢⱼ para i>j y Bᵢᵢ=Mᵢᵢ/2. Para X=g o c se toma Dₓ=XBXᵀ−B módulo 2. Como X preserva la forma cuadrática par, Dₓ es simétrica con diagonal cero. La fase de X es la polarización cuadrática suma de (Dₓ)ᵢⱼxᵢxⱼ sobre i<j, más un carácter lineal por determinar. Impuse que gᵈ sea estándar en su red fija para d=1,2,3,6, que c sea estándar en su fija, c³=1 y que ambos levantamientos conmuten. En cada fijo, la condición sobre el carácter es lineal; la diferencia de las dos composiciones también es lineal, así que basta la base. El sistema exacto sobre 𝔽₂, 130 ecuaciones y rango 30, tiene solución. En particular se puede usar el levantamiento sin fases adicionales en las redes fijas que presupone el motor de g.

Si se permite la traslación tₛ antes de c, las otras doce clases no desaparecen. En la convención tₛĉ:eˣ↦exp(2πi x·s)ĉ(eˣ), las condiciones simultáneas son

\[
 s(g^{-1}-1)\equiv hc^{-1}-h\pmod\Gamma,\qquad
 s(1+c+c^2)\equiv0\pmod\Gamma .
\]

La primera viene de la conmutación con el giro desplazado; la segunda impone orden tres. Se resuelven juntas por reducción unimodular de la matriz entera, verificando los residuos en base de Γ. Las 14 clases admiten soluciones racionales verificadas para un representante por clase (ejemplos con denominador 6 o 12, no se afirma minimalidad). En cambio, al restringir s a tener componente derecha cero, el criterio del anulador entero excluye **todos** los 192 representantes de cada una de las otras doce clases. Los 192 de cada una de las dos clases estrictas sí permiten un compensador izquierdo (algunos no lo necesitan). Por tanto, en los doce casos restantes la compensación de este giro tiene necesariamente parte derecha. Esto es un levantamiento afín en los datos de red y su extensión de signos; no calcula modularidad ni las fases mixtas sobre todos los módulos torcidos para orbifoldar por el grupo adicional.

## Espectro de las 14 clases

El motor calcula un representante de cada clase, eligiendo uno estrictamente fijo en las dos que lo permiten. En los 14 espectros: N=1, sin taquiones, chequeo de anomalías satisfecho. Las otras doce clases dan 38 vectores de carga I nula y ninguno cargado. Las dos estrictas dan esos mismos 38 y otros 12 vectores, todos de norma de carga 1 y multiplicidad uno. Su Gram separa dos componentes A₂ de seis raíces: los factores visibles en I son SU(3)₂×SU(3)₂ en la normalización de niveles del proyecto (esto no clasifica los vectores neutros respecto de Cartans adicionales).

En el sector 1 hay nueve pesos quirales por caso enriquecido. Proyectan a (3,1) + (1,3) + 3(1,1), hasta conjugación de cada factor; **ningún peso se carga a ambos factores**. Los dos tríos no nulos tienen Gram diagonal 1/3 y fuera de diagonal −1/6. El índice es nueve por peso, no tres. El ciclo preserva cada componente A₂, no fija ninguna de las doce raíces y fija tres de los nueve pesos quirales. Sobre cada trío cargado actúa como un ciclo de Weyl dentro de su propio factor, no como una permutación adicional de familias idénticas distinguida por esos pesos. Esto comprueba una coexistencia de simetría cíclica y dos factores gauge visibles, sin un espectro del Modelo Estándar ni una selección de tres familias.

~~~sh
PYTHONPATH=<pin-opus>/src:<pin-opus>/tests OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_two_codes_ternary_cycle.py --spectra
~~~
