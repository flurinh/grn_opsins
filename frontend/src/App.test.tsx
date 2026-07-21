import React from 'react';
import { fireEvent, render, screen, waitFor, within } from '@testing-library/react';
import App from './App';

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
  (global.fetch as jest.Mock).mockResolvedValue({
    ok: true,
    json: async () => ({
      entries: [
        { name: 'beta', display_name: 'Beta', length: 100 },
        { name: 'alpha', display_name: 'Alpha', length: 200 },
      ],
    }),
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
});
