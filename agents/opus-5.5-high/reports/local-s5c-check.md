# Comprobación independiente de S5c

Tarea `s5c-check`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Revisa [`s5c-decision.md`] de la rama `opus-5.5-high/s5c-decision` (0ba7ce0c), secciones 3 y 5.

## Criterio de aceptación (escrito antes de calcular)

1. **Espectro.** Reconstruir S5c desde la red con código nuevo y comparar campo a campo (cargas, sector, momento H, momento derecho) con los datos del repositorio. Recuento de fermiones de Weyl pedido en #605: 324 (S5: 300; S5b: 304).
2. **Enteros.** Coincidencia exacta de 414 / 364 / 0 / 384, o un contraejemplo explícito, o una regla equivocada con nombre y su consecuencia.
3. **Fuerzas.** El fallo de 1/α₁ (de 2,2 a 2,9) reproducido con margen de 0,3.
4. Separar lo que depende de una regla solo heurística, y decir cómo cambia la conclusión sin ella.

Dos métodos para cada recuento. Los acoplos de orden 5 no se recalculan aquí.
