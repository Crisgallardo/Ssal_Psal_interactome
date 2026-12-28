# FASTA de surfaceome/secretoma y de receptores (28-dic-2026)

Dos juegos de secuencias, por separado, para cruzar con las tablas de expresión génica
y para el co-folding del paso 3.

## Lado patógeno — *P. salmonis* (surfaceome + secretoma)

Las secuencias son la **proteína representativa de cada cluster** del pangenoma
(93 ensambles RefSeq), descargadas de NCBI protein por su accesión `WP_`.
El largo de las 773 coincide exactamente con el que predijo TMbed en el paso 1,
así que las secuencias son las mismas que se usaron para el surfaceome.

| archivo | n | contenido |
|---|---|---|
| `psalmonis_surfaceome_secretome.faa` | 773 | todos los clusters de superficie (OMP, secretadas/periplásmicas, membrana con PS) |
| `psalmonis_surfaceome_core181.faa` | 181 | presentes en ≥95% de LF-89 y de EM-90; punto de partida del co-folding |
| `psalmonis_surfaceome_genogrupo25.faa` | 25 | específicos de genogrupo (12 LF-89, 13 EM-90); marcadores de cepa |
| `psalmonis_surfaceome_ids.csv` | 773 | tabla de IDs: accesión, ensamble, clase, tipo, producto, largo, frecuencias por genogrupo |

Cabecera de cada secuencia:

```
>WP_017376423.1 clase=MPS tipo=core-ambos f_LF89=1.000 f_EM90=1.000 L=686 asm=GCF_000576045.2 product="vWA domain-containing protein"
```

`clase` es `OMP` (barril beta), `SEC` (secretada/periplásmica) o `MPS` (membrana con
péptido señal). Para mapear expresión del patógeno (RNA-seq dual), la clave es la
accesión `WP_`; el cluster agrupa ortólogos de los 93 genomas, así que la accesión
representativa no es la del genoma concreto que se secuenció: conviene mapear contra
el proteoma de la cepa usada y traducir con `psalmonis_surfaceome_ids.csv`.

## Lado hospedador — *S. salar* (receptores de inmunidad y adhesión)

Secuencias de UniProt (taxón 8030), las mismas 216 entradas curadas del paso 2.

| archivo | n | contenido |
|---|---|---|
| `ssalar_receptores_216.faa` | 216 | receptores curados (TLR, lectinas tipo C, scavenger, complemento, integrinas, MHC, etc.) |
| `ssalar_receptores_tier0_32.faa` | 32 | panel tier-0 priorizado por literatura |
| `ssalar_receptores_ids.csv` | 216 | tabla de IDs: accesión UniProt, gen, proteína, familia, largo, PS, TM |
| `ssalar_receptores_refseq_suplemento.faa` | 2 | integrina beta-1 y beta-3 completas desde RefSeq |

Cabecera:

```
>Q8HWJ0 gen=UBA familia="MHC clase I" L=365 PS=False TM=True proteina="MHC class I"
```

Para cruzar con las tablas de expresión, el campo `gen=` trae el símbolo o el
identificador `LOC...` de NCBI Gene, que es la clave habitual de las matrices de
conteos de *S. salar*. La accesión UniProt está al inicio de la cabecera.

### Dos avisos

- **Entradas truncadas.** `C0PUP8` (integrina beta-1, 360 aa) y `B5XEH9` (integrina
  beta-3, 131 aa) están incompletas en UniProt; van marcadas con `trunc=1` en la
  cabecera. Las versiones completas están en el suplemento RefSeq:
  `XP_014046268.2` (800 aa) y `XP_014048308.2` (787 aa). Úsalas para plegar.
  Ojo: el genoma es pseudotetraploide y hay varios parálogos de cada una; se eligió
  la isoforma anotada sin sufijo.
- **Anotación automática.** De las 90.179 entradas del taxón 8030 solo 161 están
  revisadas, así que casi toda la anotación de estos receptores es automática.

## Reproducir

`scripts/build_fastas.py` del repositorio, a partir de las tablas de IDs y de las
descargas de NCBI y UniProt.
