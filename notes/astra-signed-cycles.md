# R2464 · Qué puede acoplarse cuando solo quedan dos desplazamientos

**Estado simbólico.** [Control exacto](../tests/test_astra_signed_cycles.py). Trabajamos con amplitudes reales en una representación finita. No se presupone un espacio macroscópico 4D ni una compactificación. Sí se eligen dos copias del bloque y una acción especial en las hebras solas.

## Operaciones y movimientos comunes

En cada copia hay anillos de 1, 2, 3 y 6 sitios. El giro g avanza un sitio en todos. Cada anillo tiene un movimiento constante, por lo que g deja ocho. Añadimos una reflexión r que lleva el sitio i al sitio −i módulo la longitud del anillo e invierte el signo de la amplitud en todos los anillos con más de un sitio. Así r² = 1 y r g r = g⁻¹. El grupo tiene doce elementos, pero el giro sigue siendo de orden seis. Esto no produce por sí mismo frecuencias de 1/12.

En los seis anillos largos una constante igual a su negativo vale cero. Quedan los dos movimientos de las hebras solas. El control sin signo deja los ocho. Se ha impuesto la distinción entre hebras solas y anillos. La dimensión del espacio fijo no determina si los momentos son continuos. Una identificación por reflexión puede dejar una dirección extensa sin simetría de traslación.

## Una interacción permitida

Sea xᵢ la amplitud en el sitio i de un anillo de seis. Probamos el término cúbico

    C(x) = suma sobre i de xᵢ² × (xᵢ₊₁ − xᵢ₋₁).

El giro cambia el origen de la suma. Al reflejar se intercambian los vecinos y el signo adicional compensa el cambio. Sin el signo este término queda prohibido. Se pueden sumar las dos copias. Para dos ondas de amplitudes a y b tomamos

    u = (0, 1,  1, 0, −1, −1)
    v = (0, 1, −1, 0,  1, −1)
    C(a u + b v) = 4 a² b − 4 b³.

Son ondas seno de una y dos oscilaciones por seis sitios. Cada una es fija bajo r, pero ninguna bajo g. El término mixto permite combinar dos sextos con un tercio de sentido contrario. La misma elección permite también tres tercios. Si solo se retienen los dos vectores fijos, el cúbico se anula.

**Decisión.** Conservar el signo como candidato para una interacción entre estados compuestos. Un tensor permitido puede tener coeficiente físico cero. Antes de interpretarlo como interacción de materia, construir el par de sectores g y g⁻¹ intercambiados por r, incluir la otra mitad de la cuerda y comprobar la proyección del canal con giros g, g y g⁻². Comparar con el control sin signo. Aquí no se han derivado el vacío, el espín, el gravitón ni la masa de una partícula.
