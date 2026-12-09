# Python API

TaxSeedo is mainly a command line tool, but its modules can be used directly:

```python
from taxseedo.classify import Classifier
from taxseedo.database import SeedDatabase
from taxseedo.samples import collect_samples

database = SeedDatabase.open("/path/to/TaxSeedoDB")
classifier = Classifier(database, kingdoms=["bacteria"], rank="species")
[sample] = collect_samples(["genome.fasta"])
[result] = classifier.classify_sample(sample)
print(result.top_hit)
```

## Classification

```{eval-rst}
.. automodule:: taxseedo.classify
   :members:
```

## Database

```{eval-rst}
.. automodule:: taxseedo.database
   :members:
```

## Seeds

```{eval-rst}
.. automodule:: taxseedo.seeds
   :members:
```

## Inputs

```{eval-rst}
.. automodule:: taxseedo.samples
   :members:
```

## ANI, merge and visualisation

```{eval-rst}
.. automodule:: taxseedo.ani
   :members:

.. automodule:: taxseedo.merge
   :members:

.. automodule:: taxseedo.visualise
   :members:
```
