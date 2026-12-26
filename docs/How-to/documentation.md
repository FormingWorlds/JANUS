# Documentation development

JANUS uses [Zensical](https://zensical.org/docs/get-started/) to build the Markdown files in [docs](https://github.com/FormingWorlds/JANUS/tree/main/docs). Work from the repository root, beside `mkdocs.yml`.

## Local development

In your Python environment, install the documentation dependencies and start a local preview.

```bash
python -m pip install -e ".[docs]"
zensical serve
```

Open the address in the terminal. The preview updates as you edit the pages.

!!! note "Using a different port"
    If port 8000 is busy, choose a free port.

    ```bash
    zensical serve -a 127.0.0.1:8001
    ```

For a preview on a remote server, use SSH local port forwarding. For example, set `LocalForward 4000 localhost:8000` in the `Host` section for that server in `~/.ssh/config` on your computer. Connect to the server, start the preview on port 8000 and open `http://localhost:4000` on your computer.

## Documentation structure

| Task | Use |
| --- | --- |
| Run a worked example | `docs/Tutorials/` |
| Complete one task | `docs/How-to/` |
| Understand a model or method | `docs/Explanations/` |
| Check a result against a reference | `docs/Validation/` |
| Find a publication or source detail | `docs/Reference/` |
| Contribute or contact the team | `docs/Community/` |

## Adding a new page

1. Create a Markdown file in the appropriate directory.
2. Add it under `nav` in `mkdocs.yml`. Paths here start at `docs/`. For example, the installation page is `How-to/installation.md`.
3. Link to it from a related page. Markdown links and image paths start at the directory of the page that contains them. From this page the link is `[Installation](installation.md)`.
4. Check the navigation, links, code blocks, equations and figures in the preview. Check both colour schemes.
5. Stop the preview and run the same clean build as the deployment workflow.

```bash
zensical build --clean
```

Open the generated page under `site/` and check that it contains the expected text and figures.
