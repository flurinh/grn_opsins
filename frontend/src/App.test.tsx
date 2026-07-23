import React from 'react';
import { fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import App, { prependRetainedAnnotations } from './App';

beforeEach(() => {
  global.fetch = jest.fn().mockResolvedValue({
    ok: true,
    json: async () => ({ entries: [] }),
  });
});

afterEach(() => {
  jest.restoreAllMocks();
});

test('renders the website navigation and canonical Zenodo citation', async () => {
  render(<App />);
  await waitFor(() => {
    expect(screen.queryByText('Loading catalog…')).not.toBeInTheDocument();
  });
  expect(screen.getByRole('button', { name: 'Catalog' })).toBeInTheDocument();
  expect(screen.queryByRole('button', { name: 'Annotate' })).not.toBeInTheDocument();
  fireEvent.click(screen.getByRole('button', { name: 'About / Contact' }));
  const zenodo = screen.getByRole('link', { name: '10.5281/zenodo.21473640' });
  expect(zenodo).toHaveAttribute(
    'href',
    'https://doi.org/10.5281/zenodo.21473640'
  );
});

test('sorts the catalog in both directions from column headers', async () => {
  (global.fetch as jest.Mock).mockImplementation(async (input: RequestInfo) => {
    const entries = String(input).endsWith('/catalog')
      ? [
          { name: 'beta', display_name: 'Beta', length: 100 },
          { name: 'alpha', display_name: 'Alpha', length: 200 },
        ]
      : [];
    return { ok: true, json: async () => ({ entries }) };
  });

  render(<App />);
  await screen.findByText('Alpha');

  let rows = screen.getAllByRole('row');
  expect(within(rows[1]).getByText('Alpha')).toBeInTheDocument();

  fireEvent.click(screen.getByRole('button', { name: 'Sort by Len' }));
  rows = screen.getAllByRole('row');
  expect(within(rows[1]).getByText('Beta')).toBeInTheDocument();

  fireEvent.click(screen.getByRole('button', { name: 'Sort by Len' }));
  rows = screen.getAllByRole('row');
  expect(within(rows[1]).getByText('Alpha')).toBeInTheDocument();
});

test('shows a batch as query/reference pairs above the canonical table', async () => {
  (global.fetch as jest.Mock).mockImplementation(async (input: RequestInfo) => {
    const url = String(input);
    if (url.endsWith('/reference')) {
      return {
        ok: true,
        json: async () => ({
          columns: ['1.50'],
          rows: [
            {
              name: 'ref1',
              values: ['A1'],
              metadata: { function: 'Proton Pump' },
            },
            {
              name: 'ref2',
              values: ['V2'],
              metadata: { function: 'Anion Channel' },
            },
          ],
        }),
      };
    }
    if (url.endsWith('/annotate/fasta')) {
      return {
        ok: true,
        json: async () => ({
          results: [
            {
              name: 'query-1',
              sequence_length: 20,
              alignment_reference: 'ref1',
              annotations: [{ residue: 'G', position: 10, grn: '1.50' }],
              columns: ['1.50'],
              values: ['G10'],
              missing_count: 19,
            },
            {
              name: 'query-2',
              sequence_length: 20,
              alignment_reference: 'ref2',
              annotations: [{ residue: 'L', position: 12, grn: '1.50' }],
              columns: ['1.50'],
              values: ['L12'],
              missing_count: 19,
            },
          ],
        }),
      };
    }
    return { ok: true, json: async () => ({ entries: [] }) };
  });

  render(<App />);
  fireEvent.click(screen.getByRole('button', { name: 'Reference GRNs' }));
  await screen.findByText('Annotate sequences');
  const upload = document.querySelector('#fasta-upload') as HTMLInputElement;
  const inputClick = jest.spyOn(upload, 'click');
  fireEvent.click(screen.getByRole('button', { name: 'Upload FASTA' }));
  expect(inputClick).toHaveBeenCalledTimes(1);
  fireEvent.change(upload, {
    target: { files: [new File(['>q\nAAAAAAAAAAAAAAAAAAAA'], 'queries.fasta')] },
  });

  await screen.findByText('Annotated · query-1');
  let rows = screen.getAllByRole('row');
  expect(within(rows[1]).getByText('Annotated · query-1')).toBeInTheDocument();
  expect(within(rows[2]).getByText('↳ Aligned reference · ref1')).toBeInTheDocument();
  expect(within(rows[3]).getByText('Annotated · query-2')).toBeInTheDocument();
  expect(within(rows[4]).getByText('↳ Aligned reference · ref2')).toBeInTheDocument();
  expect(within(rows[5]).getByText('ref2')).toBeInTheDocument();
  expect(within(rows[6]).getByText('ref1')).toBeInTheDocument();

  fireEvent.click(screen.getByRole('button', { name: 'Proton Pump' }));
  rows = screen.getAllByRole('row');
  expect(rows).toHaveLength(6);
  expect(within(rows[5]).getByText('ref1')).toBeInTheDocument();

  fireEvent.click(screen.getByRole('button', { name: 'Clear annotations' }));
  expect(screen.queryByText('Annotated · query-1')).not.toBeInTheDocument();
});

test('retains sequential annotations newest-first with stable unique names', () => {
  const result = {
    name: 'query',
    sequence_length: 20,
    alignment_reference: 'ref1',
    annotations: [{ residue: 'G', position: 10, grn: '1.50' }],
    columns: ['1.50'],
    values: ['G10'],
    missing_count: 19,
  };

  const retained = prependRetainedAnnotations([], [result]);
  const next = prependRetainedAnnotations(retained, [result, result]);

  expect(next.map((item) => item.name)).toEqual(['query_2', 'query_3', 'query']);
});

test('opens catalog names in the structure viewer and keeps references as plain text', async () => {
  (global.fetch as jest.Mock).mockImplementation(async (input: RequestInfo) => {
    const url = String(input);
    if (url.endsWith('/catalog')) {
      return {
        ok: true,
        json: async () => ({
          entries: [
            {
              name: 'GtACR2',
              display_name: 'GtACR2',
              function: 'Anion Channel',
              reference: 'A reference paper',
            },
          ],
        }),
      };
    }
    if (url.endsWith('/structures')) {
      return {
        ok: true,
        json: async () => ({
          entries: [
            {
              structure_id: 'gtacr2_model_0',
              structure_type: 'predicted',
              n_atoms: 1,
              n_grn_residues: 1,
              name: 'GtACR2',
              display_name: 'GtACR2',
              species: null,
              function: 'Anion Channel',
              function_detail: null,
              pdb_id: null,
            },
          ],
        }),
      };
    }
    if (url.includes('/structures/gtacr2_model_0')) {
      return {
        ok: true,
        json: async () => ({
          structure_id: 'gtacr2_model_0',
          structure_type: 'predicted',
          pdb: '',
          residue_grn: {},
          grn_residue: {},
          metadata: null,
        }),
      };
    }
    if (url.endsWith('/grn-functions')) {
      return { ok: true, json: async () => ({ cards: [] }) };
    }
    return { ok: true, json: async () => ({ entries: [] }) };
  });

  render(<App />);
  const name = await screen.findByRole('button', { name: 'GtACR2' });
  expect(screen.getByText('A reference paper').closest('a')).toBeNull();
  fireEvent.click(name);

  await waitFor(() => {
    expect(global.fetch).toHaveBeenCalledWith(
      expect.stringContaining('/structures/gtacr2_model_0')
    );
  });
  expect(screen.getByRole('button', { name: 'Structure' })).toHaveClass('active');
});

test('opens GRN examples in the structure viewer with that GRN selected', async () => {
  (global.fetch as jest.Mock).mockImplementation(async (input: RequestInfo) => {
    const url = String(input);
    if (url.endsWith('/catalog')) {
      return { ok: true, json: async () => ({ entries: [] }) };
    }
    if (url.endsWith('/structures')) {
      return {
        ok: true,
        json: async () => ({
          entries: [
            {
              structure_id: 'gtacr2_model_0',
              structure_type: 'predicted',
              n_atoms: 1,
              n_grn_residues: 1,
              name: 'GtACR2',
              display_name: 'GtACR2',
              species: null,
              function: 'Anion Channel',
              function_detail: null,
              pdb_id: null,
            },
          ],
        }),
      };
    }
    if (url.endsWith('/grn-functions')) {
      return {
        ok: true,
        json: async () => ({
          cards: [
            {
              family: 'Anion Channel',
              protein_function: 'Light-gated anion channel',
              protein_example: 'GtACR2 / Example2 / Example3 / Example4 / Example5 / Example6',
              grn: '1.50',
              function: 'Residue G anchors the helix.',
            },
          ],
        }),
      };
    }
    if (url.includes('/structures/gtacr2_model_0')) {
      return {
        ok: true,
        json: async () => ({
          structure_id: 'gtacr2_model_0',
          structure_type: 'predicted',
          pdb: '',
          residue_grn: { '10': '1.50' },
          grn_residue: { '1.50': { resi: 10, res1: 'G' } },
          metadata: null,
        }),
      };
    }
    return { ok: true, json: async () => ({ entries: [] }) };
  });

  render(<App />);
  fireEvent.click(screen.getByRole('button', { name: 'GRN Overview' }));
  await screen.findByRole('button', { name: 'Example5' });
  expect(screen.queryByRole('button', { name: 'Example6' })).not.toBeInTheDocument();
  const expand = screen.getByRole('button', { name: 'Show 1 more example' });
  expect(expand).toHaveTextContent('[+]');
  fireEvent.click(expand);
  expect(screen.getByRole('button', { name: 'Example6' })).toBeInTheDocument();
  const example = await screen.findByRole('button', { name: 'GtACR2' });
  fireEvent.click(example);

  expect(await screen.findByText(/1 selected/)).toBeInTheDocument();
  expect(screen.getByRole('button', { name: 'Structure' })).toHaveClass('active');
  expect(screen.queryByText(/^Example:/)).not.toBeInTheDocument();
});
