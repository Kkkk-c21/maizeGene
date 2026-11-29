# Scoring entry repair

The initial evaluation reached the validated Corpus reader and failed at the unused mask branch.

```text
File "D:\cyq\maizeGene\experiments\evidence_provenance_v4\evaluate_v4.py", line 66, in main
    b=c.score('S7','strict',mask,em,legacy,'Mean');n=c.plans['strict',mask,'S7'][2]
File "D:\cyq\maizeGene\experiments\rag_multitrait_optimization_v2\evaluate_v2.py", line 70, in score
    idx,src,count=self.plans[mode,mask,scheme]
KeyError: ('strict', True, 'S7')
```

The frozen folds did not require that branch, so Corpus had correctly omitted its cache. The V4 evaluator now iterates the actual mask flags used by each trait's frozen folds. The correction changes cache access only. V2 code, inputs, model parameters, split definitions and encoded vectors were preserved. The successful rerun recomputed 1,440 available E0 method/fold/space records and matched V2 Recall and MRR.

The wrapper failure remains in remaining_pipeline.log. The evaluation.log file contains the successful retry. This record preserves the original captured inner exception.
