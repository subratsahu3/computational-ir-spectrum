import { defineConfig } from 'vite';
import react from '@vitejs/plugin-react';

export default defineConfig({
  base: '/computational-ir-spectrum/',
  plugins: [react()],
  build: {
    outDir: 'dist',
    sourcemap: false,
  },
});
