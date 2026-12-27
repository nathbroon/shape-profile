# Shape & Profile — static app, no backend, no outbound network at runtime.
#
#   docker build -t shape-profile .
#   docker run --rm -p 8080:8080 shape-profile
#
# For an air-gapped site, build once where there is a network, then
#   docker save shape-profile | gzip > shape-profile.tar.gz
# and load that on the target host.

FROM nginx:1.27-alpine

LABEL org.opencontainers.image.title="Shape & Profile" \
      org.opencontainers.image.description="3D shape and pharmacophore screening with property-profile ranking. Runs entirely in the browser." \
      org.opencontainers.image.licenses="MIT"

COPY deploy/nginx.conf /etc/nginx/conf.d/default.conf
COPY index.html config.json manifest.webmanifest favicon.ico /usr/share/nginx/html/
COPY assets/ /usr/share/nginx/html/assets/
COPY js/     /usr/share/nginx/html/js/
COPY vendor/ /usr/share/nginx/html/vendor/
COPY data/   /usr/share/nginx/html/data/

EXPOSE 8080
HEALTHCHECK --interval=30s --timeout=3s \
  CMD wget -qO- http://127.0.0.1:8080/config.json > /dev/null || exit 1
