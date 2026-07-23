# Rhodo image release

The backend image contains the pinned and checksum-validated Zenodo ground-truth
bundle. Production containers do not download data at startup.

## Build and validate locally

Release builds must start from a clean checkout with the recorded `protos`
submodule revision available.

```bash
./scripts/release-rhodo-images.sh 1.1.0
```

The script builds Linux/AMD64 backend and frontend images, forces a fresh
Zenodo download, records the source commit as an OCI label, and validates both
images. It creates both a release tag and a `sha-<commit>` tag.

By default, images use the personal PSI registry namespace:

- `gitea.psi.ch/hidber_f/mogrn/backend:<version>`
- `gitea.psi.ch/hidber_f/mogrn/frontend:<version>`

Override `BACKEND_REPO` and `FRONTEND_REPO` when building directly for the
canonical `gitea.psi.ch/images` namespace.

## Push

```bash
docker login gitea.psi.ch
./scripts/release-rhodo-images.sh 1.1.0 --push
```

Never overwrite a version already deployed by `WebHosting_DMZ`. If the images
were pushed to the personal namespace, ask the PSI Linux maintainers to promote
the validated version to:

- `gitea.psi.ch/images/grn_opsins-backend:<version>`
- `gitea.psi.ch/images/grn_opsins-frontend:<version>`

## Deploy through WebHosting_DMZ

Create a branch from the current `linux/WebHosting_DMZ:main`, update the two
Rhodo image tags in `docker-compose.yaml`, and open a pull request back to that
branch. The backend service should have `restart: always`, matching the
frontend.

After deployment, verify the embedded dataset and application:

```bash
curl -fsS https://rhodo.psi.ch/api/health
curl -fsS https://rhodo.psi.ch/api/structures
```

For a new Zenodo dataset version, update and review the pinned record, DOI, and
archive checksum in the source before building a new image version.
