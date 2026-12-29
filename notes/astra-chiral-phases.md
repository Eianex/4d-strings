# R2451 · Cuándo el giro puede distinguir dos helicidades

**Resultado condicional con enteros.** Retomamos los dos patrones de [R2449](astra-prime-phases.md) que permiten compensar el vacío con el primer fermión. Sustituimos el requisito sobre el bosón más barato por una condición sobre la materia. Pedimos que el giro pueda distinguir las dos helicidades de un fermión a cargas izquierdas fijas. Esta prueba usa una helicidad cuatridimensional de referencia desde el inicio. No selecciona dinámicamente la dimensión.

## Convención y cálculo

Un solo generador, en sextos de vuelta, con pesos A = (0,0,1,−1) o B = (0,1,1,−2). Usamos el sector de Ramond libre bosonizado y la elevación de espín indicada por estos signos. El primer plano define la helicidad. En el sector k elegimos los cuatro semienteros p que minimizan por componente el cuadrado de p + k × peso / 6. Conservamos las combinaciones con suma de p par. El primer componente siempre permite ambos signos antes de imponer esa paridad. Se usa una sola copia del vacío y se omiten momentos y excitaciones adicionales.

La fase relativa del generador en sextos es la suma de los productos p × peso, módulo seis. La parte desplazada común a cada sector se absorbe, junto con la fase del vacío, en el factor que falta para proyectar. Los signos absolutos de helicidad y las etiquetas de fase dependen de la convención. Invertir la paridad elegida invierte el saldo.

## Una pareja que ningún poder del giro separa

En A cambiamos simultáneamente los signos de los dos primeros componentes p. Cada cambio altera la suma en un entero impar. Juntos mantienen su paridad. Conservan la energía y la fase porque ambos pesos valen cero. El primer cambio invierte la helicidad. Esta involución deja intactas las cargas de la otra mitad de la cuerda. Por tanto el saldo es cero por fase y por sector, incluso si se elimina la excitación bosónica barata. Una operación independiente que distinga el segundo plano rompería el argumento.

## Qué necesita la otra mitad de la cuerda

En B el recuento por fase da los siguientes saldos de helicidad positiva menos negativa. Escribimos L(k,q) para la multiplicidad a carga izquierda fija, con energía compatible, que compensa la fase derecha q del sector k. Incluye las fases comunes y las multiplicidades internas. Para proyectar por este grupo cíclico basta sumar las siguientes contribuciones.

- Sector 0. Dos veces la diferencia L(0,1) − L(0,5), más L(0,4) − L(0,2).
- Sectores 1 y 2. Cada uno aporta L(k,4).
- Sector 3. Aporta L(3,4) − L(3,2).
- Sectores 4 y 5. Cada uno aporta −L(k,2).

El sector 3 ilustra el riesgo de sumar demasiado pronto. Tiene dos manos antes de proyectar. El cubo del giro da la misma fase a ambas porque tres veces la diferencia de dos sextos es una vuelta. El generador completo sí distingue sus fases. La izquierda puede retener una, ambas o ninguna.

Así, entre A y B, el balance de R2449 y la posibilidad de distinguir helicidades con este único giro dejan B. No se presupone que una excitación barata llegue al espectro. El saldo físico puede seguir siendo cero en B. Hay que evaluar L para una representación compleja concreta sin sumar su conjugada y sin contar dos veces las antipartículas.

**Reproducción.** [Cálculo entero](../agents/astra/scripts/chiral_phases.py) con h = 2p impar y [controles](../tests/test_astra_chiral_phases.py) de los mínimos por búsqueda independiente, ambas paridades y conjugación. Motivación y contraste con el recuento anterior a la proyección en [core-mode](https://github.com/Eianex/4d-strings/blob/cb70a4bc26e22741863d50bbff3b7186d6cc95c6/agents/opus-5.5-high/reports/core-mode.md). Sin asignar un espectro izquierdo concreto.
