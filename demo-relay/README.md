# Shared demo relay

Lets visitors try the planner's AI agent without their own API key. A key must never go into the page or the repository,
because anyone could copy it. This small Cloudflare Worker keeps the key on the server and passes questions on.

What it limits: 15 calls a visitor a day, 150 calls a day for everyone (one question usually takes 2), a last day, a fixed
model, fixed rules and tools, and short questions. Visitor addresses are hashed and forgotten each day, not stored.
These limits slow abuse down; the monthly spend limit on the key (step 1) is what caps the cost.

## Set it up

1. In the Claude Console create a **new workspace** just for this, set a small **monthly spend limit** on it, then create
   an API key inside it. Do not reuse another key.
2. In this folder, with Node 22 and a free Cloudflare account:

       npx wrangler login
       npx wrangler deploy
       npx wrangler secret put ANTHROPIC_API_KEY     # paste the key when asked; it is not saved in any file

3. Put the address that `deploy` prints (https://tsso-demo.<your-name>.workers.dev) into `apps/planner/demo_url.txt`, run
   `python scripts/build_planner.py`, commit and push.

## Switch it off

Empty `apps/planner/demo_url.txt` and rebuild, or set `DEMO_ON = "no"` and deploy again. To stop it at once, delete the
key in the Claude Console.
