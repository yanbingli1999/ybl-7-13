import { Router, Request, Response } from 'express';
import { v4 as uuidv4 } from 'uuid';
import { createStore } from '../storage/fileStore.js';
import type { VariableCorrelation, Variable, CreateCorrelationDto, UpdateCorrelationDto } from '../../shared/types.js';

const router = Router();
const correlationsStore = createStore<VariableCorrelation>('correlations');
const variablesStore = createStore<Variable>('variables');
const projectsStore = createStore<{ id: string; updatedAt?: string }>('projects');

function normalizePair(a: string, b: string): [string, string] {
  return a < b ? [a, b] : [b, a];
}

router.get('/project/:projectId', (req: Request, res: Response) => {
  const projectId = req.params.projectId;
  const corrs = correlationsStore.filter(c => c.projectId === projectId);
  res.json(corrs);
});

router.post('/project/:projectId', (req: Request, res: Response) => {
  const projectId = req.params.projectId;
  const dto = req.body as CreateCorrelationDto;

  if (!dto.variableIdA || !dto.variableIdB) {
    res.status(400).json({ error: '请选择两个变量' });
    return;
  }

  if (dto.variableIdA === dto.variableIdB) {
    res.status(400).json({ error: '不能选择同一个变量' });
    return;
  }

  const varA = variablesStore.getById(dto.variableIdA);
  const varB = variablesStore.getById(dto.variableIdB);
  if (!varA || !varB) {
    res.status(404).json({ error: '变量不存在' });
    return;
  }
  if (varA.projectId !== projectId || varB.projectId !== projectId) {
    res.status(400).json({ error: '变量不属于该项目' });
    return;
  }

  const coeff = Number(dto.coefficient);
  if (isNaN(coeff) || coeff < -1 || coeff > 1) {
    res.status(400).json({ error: '相关系数必须在 -1 到 1 之间' });
    return;
  }

  const [varIdA, varIdB] = normalizePair(dto.variableIdA, dto.variableIdB);

  const existing = correlationsStore.filter(
    c => c.projectId === projectId && c.variableIdA === varIdA && c.variableIdB === varIdB
  );
  if (existing.length > 0) {
    res.status(400).json({ error: '这两个变量的相关性已存在' });
    return;
  }

  const now = new Date().toISOString();
  const correlation: VariableCorrelation = {
    id: uuidv4(),
    projectId,
    variableIdA: varIdA,
    variableIdB: varIdB,
    coefficient: coeff,
    createdAt: now,
    updatedAt: now,
  };

  const created = correlationsStore.create(correlation);
  projectsStore.update(projectId, { updatedAt: now });
  res.status(201).json(created);
});

router.put('/:id', (req: Request, res: Response) => {
  const existing = correlationsStore.getById(req.params.id);
  if (!existing) {
    res.status(404).json({ error: '相关性不存在' });
    return;
  }

  const dto = req.body as UpdateCorrelationDto;
  const updates: Partial<VariableCorrelation> = { updatedAt: new Date().toISOString() };

  if (dto.coefficient !== undefined) {
    const coeff = Number(dto.coefficient);
    if (isNaN(coeff) || coeff < -1 || coeff > 1) {
      res.status(400).json({ error: '相关系数必须在 -1 到 1 之间' });
      return;
    }
    updates.coefficient = coeff;
  }

  const updated = correlationsStore.update(req.params.id, updates);
  if (updated) {
    projectsStore.update(existing.projectId, { updatedAt: new Date().toISOString() });
  }
  res.json(updated);
});

router.delete('/:id', (req: Request, res: Response) => {
  const existing = correlationsStore.getById(req.params.id);
  if (!existing) {
    res.status(404).json({ error: '相关性不存在' });
    return;
  }

  const projectId = existing.projectId;
  correlationsStore.delete(req.params.id);
  projectsStore.update(projectId, { updatedAt: new Date().toISOString() });

  res.json({ success: true });
});

export default router;
