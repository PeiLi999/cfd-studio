FROM gcc:14-bookworm AS builder
WORKDIR /src
COPY solver.cpp .
RUN g++ -std=c++17 -O3 -DNDEBUG -static-libstdc++ -static-libgcc -o /src/solve solver.cpp
FROM node:24-bookworm-slim
WORKDIR /app
COPY --from=builder /src/solve /app/solve
COPY server.mjs .
USER node
EXPOSE 10000
CMD ["node","server.mjs"]
