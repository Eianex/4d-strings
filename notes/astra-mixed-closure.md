# Cierre por clase y desplazamiento del vacío

## Qué mide el criterio

Revisión de [origin-9, §§4–5, versión de trabajo 0b54a13c](https://github.com/Eianex/4d-strings/blob/0b54a13c/agents/opus-5.5-high/reports/origin-9.md).
Separo los campos según su carga derecha. Cada clase es un subespacio
físicamente distinguible una vez fijados esos operadores de carga. El
control es independiente de la base dentro del subespacio y de permutar
las clases. No he probado invariancia bajo cambios de presentación que
mezclen clases. Una trayectoria con un solo parámetro puede requerir
muchas clases a la vez. La ausencia de una trayectoria dentro de cada una
por separado no decide la ausencia de una torre ligera.

Trabajo con el ejemplo supersimétrico a. Impongo métrica canónica,
término de Fayet–Iliopoulos (FI) positivo por la traza de las cargas de los
multipletes quirales, dilatón fijo, y la regla de cobertura de origin-9.
Uso unidades en que el factor común de FI vale uno. Es una aproximación
local de teoría efectiva. No incorporo correcciones generales de la
métrica, potencial no perturbativo ni campos masivos adicionales.

## R2411 · Las cinco letras no bastan al añadir FI

**Extracción numérica independiente.** Solo tomo la base decimal publicada.
Enumero por factorización QR hasta norma euclídea al cuadrado 3 con margen
0,000001. Selecciono norma izquierda al cuadrado 2 y derecha 1 para los
escalares y derecha 0 para las raíces. Los nueve ejes se orientan exigiendo
tres signos iguales en cada peso derecho, con dos soluciones opuestas.
Conjugar todo invierte también la traza. Quedan 312 componentes en 80
clases. Uso productos izquierdos por tres, redondeados con error menor
que 0,00001. Los certificados siguientes son enteros sobre esos datos.
No certifican la base decimal de origen.

**Prueba.** G registra los productos con 22 pesos independientes. Escribo
f para la suma de todas sus columnas y x para los módulos cuadrados de
los campos activos. El equilibrio de Cartan exige G activo por x más f
igual a cero. De las 126 elecciones de cinco letras, 120 tienen un
separador de signo y seis admiten solución racional no negativa.

En estas seis es imprescindible imponer también las componentes no
diagonales de los cuatro factores de dos colores. Para un doblete puro
(a,b) la longitud de su vector de momentos es |a|² + |b|² en unidades de
matrices de Pauli, por la identidad entre las componentes 2 Re(a* b),
2 Im(a* b) y |a|² − |b|². No puede superar la suma de las normas cuadradas
de todos los demás dobletes del factor, incluso si hay campos con dos
índices. Si un factor solo ve una matriz de dos por dos M, su equilibrio
obliga a que M M† sea proporcional a la identidad. Por igualdad de valores
singulares también lo es M† M. Por tanto esa matriz aporta momento cero
al segundo factor y se puede retirar del lado derecho de su desigualdad.
La prueba comprueba las cadenas de pesos y sus etiquetas antes de usarlo.

Estas desigualdades son Hx ≤ 0. Cada certificado da y libre y z no negativo
con yG activo + zH no negativo y yf positivo. Multiplicar por x daría
una cantidad simultáneamente no negativa y estrictamente negativa.
Los seis casos quedan excluidos. Esto no contradice el cálculo homogéneo
sin FI del informe. Todo soporte menor también cabe en alguna lista de cinco.

## R2412 · Seis letras permiten una familia continua

Tomo las letras 0,2,3,5,6,8. Para un término del superpotencial cada letra
debe aparecer una vez módulo tres. Para contribuir a una derivada se
podría añadir un campo externo, pero tendría que llevar exactamente
las letras 1,4,7. Esa clase falta en el espectro. Bajo esta regla todas
las derivadas se anulan a cualquier grado, sin ajustar coeficientes.

En el orden de filas del JSON, desde cero, tomo los módulos cuadrados
siguientes. Los demás son cero.

- Base 12 en 22,47,49,92,93,125,132,150,214,228,235,273 y 24 en 45,61,161,188.
- Sumar un parámetro real no negativo en 14,125,161,180,188,235,254,307
  y el doble del parámetro en 61.

La base cancela f y la dirección tiene suma ponderada cero. Dentro de
una misma clase ningún par activo difiere en una raíz. Así desaparecen
también los momentos no diagonales. La suma de módulos cuadrados pasa
de 240 a 240 más diez veces el parámetro. Las transformaciones gauge
unitarias preservan esa suma. Los puntos son distintos en el cociente
de soluciones de los momentos por el grupo compacto.

**Límite físico.** El rayo algebraico no autoriza a extrapolar la métrica
canónica a amplitud grande. Para hablar de un plano que se abre buscaría
una trayectoria controlada en el cociente, distancia propia divergente y
dos números independientes de momento con separación de masas que tienda
a cero. Comprobaría el crecimiento cuadrático del número de modos bajo un
corte en la ventana entre la separación y la escala de cuerda. Aquí no
he calculado esa torre ni demostrado selección de dimensión.

## Reproducción

```bash
git show 0b54a13c:agents/opus-5.5-high/data/origin9_models.json > local/origin9_models.json
OPENBLAS_NUM_THREADS=1 python agents/astra/scripts/mixed_closure.py local/origin9_models.json > local/mixed.json
python -m pytest -q tests/test_astra_mixed_closure.py
```

El optimizador propone separadores, que pueden variar entre versiones.
Las pruebas usan los guardados y verifican las desigualdades sin optimizar.
