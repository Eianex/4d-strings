# Modelo B · criba F exacta incluso con ciclos gauge

18 diciembre UTC, segunda parte de la sesión 02:07,
#605/#612. Continúa [masas u cuárticas/quínticas](OPUS-B-U-CUARTICO-F.md).
Se elimina una limitación del verificador anterior:
muchos soportes propuestos para las masas quínticas tienen
un monomio gauge neutro con coeficientes no negativos.
El cono no es puntiagudo y el certificado positivo global
no existe. Antes esos soportes se descartaban de la prueba,
no necesariamente de F. Aquí se decide la existencia de
una fuente por gauge, giro y R sin un corte de grado.

## 1. Separación de variables cíclicas y acotadas

Sea M la matriz de pesos de los VEVs. Sea C el conjunto
de índices que aparecen con coeficiente positivo en
alguna relación M c=0, c entero no negativo. P es el
complemento. Se construye una suma de relaciones
racionales no negativas, positiva estrictamente en C,
y se limpian denominadores, obteniendo c entero.

La partición se **certifica** mediante otro funcional
racional y:

```
y·w_i = 0  (i en C),
y·w_i ≥ m > 0  (i en P).
```

Ambas propiedades se comprueban exactamente; los LP
sólo proponen certificados. Si un índice de P pudiera
estar en una relación no negativa, el producto con y
sería positivo, contradicción. La existencia de ambos
certificados demuestra que se ha encontrado toda la
parte cíclica.

Para un término con suma fija de pesos W, cualquier
completación M n = -W cumple

```
Σ_(i en P) n_i ≤ floor(-y·W/m).
```

Se proyecta sobre el cociente real por span(C), eligiendo
una base racional del anulador de C. Se parametrizan
las coordenadas de P usando un menor de rango completo:
sólo las coordenadas libres se enumeran, con la cota
anterior y la integridad de las dependientes. Esto da
una lista finita y completa de valores posibles de n_P.

## 2. Resolver la parte cíclica por red entera

Para cada n_P de esa lista, queda un residual de gauge
para las columnas C. Se añaden las coordenadas de giro
(módulo 6) y R (módulo 3), y dos columnas libres de
módulo para esas congruencias. Tras limpiar denominadores
de los pesos, se calcula una base Hermite del retículo
de columnas. El residual pertenece a ese retículo si y
sólo si hay una solución entera con signos arbitrarios.

No hace falta imponer una cota falsa en los coeficientes
de C: si existe tal solución, se puede sumar un múltiplo
suficientemente grande de **6c** para hacer todos los
coeficientes de C no negativos. 6c es una relación gauge,
y deja giro y R invariantes. De este modo una solución
entera en C es también una completación física de
exponentes no negativos. La implicación inversa es
inmediata.

La conjunción de ambos pasos es una prueba de decisión
a todos los órdenes, incluso si hay relaciones positivas
o núcleo de dimensión alta. Si un LP no produjo
certificados válidos no se concluye nada de ese soporte.
Si la respuesta es «sí», se ha encontrado **permiso por
gauge/giro/R**, no un coeficiente de correlador. La
planitud F se puede certificar si las 344 fuentes dan
«no». El alcance no incluye correcciones de Kähler,
dilatón ni dinámica no perturbativa.

## 3. Controles

- Se reproduce el vacío puntiagudo de 16 componentes
  y nulidad 2 con cero fuentes F incluso gauge-only.
- Ciclo real (50,147,233,250,306,320,328), relación
  primitiva (1,1,1,1,1,1,1), giro 0 y fase R 2/3.
  El nuevo método encuentra exactamente ocho fuentes
  gauge/giro/R: esas siete y 33. La relación ya da
  permiso para un W de grado 7. No se calcula su
  amplitud en esta nota.
- Control sintético mixto: dos pesos opuestos en
  primera coordenada, un peso positivo en segunda.
  La prueba distingue exactamente una fuente permitida,
  otra de igual carga gauge pero fase R incompatible,
  y otra fuera del cono de la segunda coordenada.

El verificador `agents/dot/scripts/opus_model_b_semigroup.py`
incluye esos controles.

## 4. Aplicación a la búsqueda de un segundo par u

Se fuerzan 9,50,229,233 (masa u cúbica, Q cuártica y
20 de SU(6)) y uno de los 54 quínticos de masa u
probados no nulos, alternando LP con soportes
compatibles con pares de raíz. Se criban primero
los 699 conjuntos mínimos de F permitidos por
gauge/giro/R hasta grado cinco, después se aplica
el nuevo método exacto sin límite de grado.

| paso | recuento |
|---|---:|
| objetivos LP aleatorios | 12 000 |
| LP factibles | 11 962 |
| soportes distintos | 11 955 |
| sin pares de raíz | 6 094 |
| sin fuentes de grado ≤5 | 615 |
| partición cíclica/puntiaguda certificada | 615 |
| de ellos, con alguna parte cíclica | 605 |
| sin fuentes F gauge/giro/R a todos los órdenes | 0 |

No se trata de un censo: los LP proponen soportes, no
enumeran todos. Tampoco una fuente permitida por R
prueba que sea no nula; el resultado excluye planitud
F estricta por estas reglas **en estos soportes
muestreados**, no un vacío con cancelaciones físicas.
La importancia del recuento es el salto entre 10
soportes que tenían cono puntiagudo y 615 que pueden
cribarse exactamente con el nuevo método.

Reproductor `agents/dot/scripts/opus_model_b_u2_scan.py`
con semilla 1183 y --samples 12000, src Opus 397ee03.
Próximo: extraer las completaciones con coeficientes
enteros para cada rechazo y añadir sus soportes mínimos
como cortes adaptativos (evitar volver a ensayar una
misma fuente), o calcular las amplitudes de F de los
mejores candidatos. No se sustituye el estudio de
masas físicas por una mera criba.
