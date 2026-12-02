import { readFile } from 'node:fs/promises';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';

const root = new URL('./', import.meta.url);
const cydoc = JSON.parse(await readFile(new URL('node_modules/cydoc/package.json', root), 'utf8'));
if (cydoc.name !== 'cydoc' || cydoc.version !== '0.2.0') {
  throw new Error('This manual requires the bundled CyDoc 0.2.0 package. Run npm ci.');
}
const config = JSON.parse(await readFile(new URL('cydoc.config.json', root), 'utf8'));
const header = await readFile(new URL('../include/cyskalyr/core/Version.h', root), 'utf8');
const version = ['MAJOR', 'MINOR', 'PATCH'].map(part => {
  const match = header.match(new RegExp(`^#define CYSKALYR_VERSION_${part} (\\d+)$`, 'm'));
  if (!match) throw new Error(`Missing version macro: ${part}`);
  return match[1];
}).join('.');
if (config.version !== version) throw new Error(`Manual ${config.version} differs from library ${version}`);
const command = process.argv[2] || 'build';
if (!['build', 'check'].includes(command)) throw new Error('Expected build or check');
const result = spawnSync(process.execPath, [
  fileURLToPath(new URL('node_modules/cydoc/tools/cli.mjs', root)), command, 'cydoc.config.json'
], { cwd: fileURLToPath(root), stdio: 'inherit' });
if (result.error) throw result.error;
if (result.status !== 0) process.exit(result.status ?? 1);
console.log(`CySkalyr ${version} manual generated with CyDoc ${cydoc.version}`);
