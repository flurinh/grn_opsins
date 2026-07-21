import React from 'react';
import { fireEvent, render, screen, waitFor } from '@testing-library/react';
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
  fireEvent.click(screen.getByRole('button', { name: 'About / Contact' }));
  const zenodo = screen.getByRole('link', { name: '10.5281/zenodo.21473640' });
  expect(zenodo).toHaveAttribute(
    'href',
    'https://doi.org/10.5281/zenodo.21473640'
  );
});
