# Single-file NuGA pages (no server needed)

`npm run build` turns each `pages/<name>.ts` + `pages/<name>.html` pair into **one** file,
`dist/<name>.html`. That file contains your HTML, your TypeScript (compiled and bundled with
NuGA, D3, Three.js or anything else you import) and the NuGA WebAssembly binary. Double-click it
to open it, or e-mail it, put it on a USB stick or in a shared folder. It works offline in Chrome,
Edge, Firefox and Safari, with no server and no installation for the people you send it to.

## One-time setup

You only need Node.js (not Rust: the compiled WebAssembly is already in `packages/nuga/wasm`).

**Windows 11** (PowerShell):
```powershell
winget install OpenJS.NodeJS.LTS      # then close and reopen PowerShell
cd C:\nuga-rs\standalone              # wherever you unzipped the project
npm install
npm run build                         # creates dist\demo.html; double-click it
```
If PowerShell says *running scripts is disabled on this system*, run once:
`Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`

**macOS** (Terminal, with [Homebrew](https://brew.sh)):
```bash
brew install node
cd ~/nuga-rs/standalone
npm install
npm run build && open dist/demo.html
```

**Linux** (Ubuntu/Debian):
```bash
curl -fsSL https://deb.nodesource.com/setup_lts.x | sudo -E bash -
sudo apt-get install -y nodejs
cd ~/nuga-rs/standalone
npm install
npm run build && xdg-open dist/demo.html
```

## Making your own page

1. Copy `pages\demo.html` to `pages\mypage.html` and `pages\demo.ts` to `pages\mypage.ts`.
2. Edit `mypage.html` freely. Keep the line `<!-- NUGA-SCRIPT -->` where the code should be inserted
   (just before `</body>`).
3. Edit `mypage.ts`. Start it with:
   ```ts
   import { loadNuga, Space, Cga, Pga, Multivector } from "../src/nuga";
   await loadNuga();
   ```
   Then use the NuGA API (see the website's Guide and API pages) and the DOM, D3 or Three.js.
4. Build it with `npm run build -- mypage` (same command on every OS), or use `npm run watch` to rebuild every time you save.
   Reload the page in the browser (F5) to see the change.
5. Send `dist/mypage.html` (Windows: `dist\mypage.html`) to anyone.

Other libraries: `npm install <package>` in this folder, then `import` it in your `.ts` file. It is
bundled into the page automatically. `npm run check` type-checks your code. VS Code also shows errors
as you type.

## After you update NuGApy

Run `./port.sh` (on Windows inside WSL; see the main README) so `packages/nuga` holds the new build,
then `npm run build` here again. Pages pick up the new WebAssembly automatically.
