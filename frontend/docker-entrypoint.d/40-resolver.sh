#!/bin/sh
# Write nginx's DNS resolver from the container's own /etc/resolv.conf.
# Works on Docker (embedded DNS 127.0.0.11) and Kubernetes (cluster DNS).
# The official nginx image runs every *.sh in /docker-entrypoint.d/ before
# launching nginx, so this lands before the config is loaded.
set -e
ns=$(awk '/^nameserver/ {print $2; exit}' /etc/resolv.conf 2>/dev/null)
echo "resolver ${ns:-127.0.0.11} valid=10s ipv6=off;" > /etc/nginx/conf.d/resolver.conf
echo "[40-resolver] using resolver ${ns:-127.0.0.11}"
