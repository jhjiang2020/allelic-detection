"""TLS helper from the source project."""

import ssl


def _ssl_context():
    """This machine's python.org Python 3.12 ships no CA bundle at its OpenSSL
    path (ssl.get_default_verify_paths() reports cafile=None), so a plain
    urlopen against ldlink.nih.gov dies with CERTIFICATE_VERIFY_FAILED even
    though curl works fine. certifi is installed alongside pyBigWig/deepTools,
    so use its bundle when present and fall back to the default otherwise."""
    try:
        import certifi

        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ssl.create_default_context()
