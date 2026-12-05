FROM --platform=$BUILDPLATFORM golang:1.27 AS build
ARG VERSION=dev
ARG TARGETOS
ARG TARGETARCH
WORKDIR /src
COPY go.mod go.sum ./
RUN go mod download
COPY . .
# Cross-compile natively instead of emulating the target architecture.
RUN CGO_ENABLED=0 GOOS=${TARGETOS} GOARCH=${TARGETARCH} \
    go build -trimpath -ldflags="-s -w -X main.version=${VERSION}" -o /out/snpdex ./cmd/snpdex \
 && mkdir /out/data

FROM gcr.io/distroless/static-debian13:nonroot
LABEL org.opencontainers.image.title="snpdex" \
      org.opencontainers.image.description="Explore your raw DNA data against ClinVar, ClinPGx and the GWAS Catalog, locally." \
      org.opencontainers.image.source="https://github.com/frostyslav/snpdex" \
      org.opencontainers.image.licenses="MIT"
COPY --from=build /out/snpdex /usr/local/bin/snpdex
# A named volume mounted here inherits this ownership on first use.
COPY --from=build --chown=65532:65532 /out/data /data
ENV SNPDEX_DATA_DIR=/data \
    SNPDEX_ADDR=0.0.0.0:8080 \
    OLLAMA_URL=http://host.docker.internal:11434
VOLUME /data
EXPOSE 8080
HEALTHCHECK --interval=30s --timeout=5s --start-period=5s --retries=3 CMD ["/usr/local/bin/snpdex", "healthcheck"]
ENTRYPOINT ["/usr/local/bin/snpdex"]
CMD ["serve"]
