"""HTTPS set-up shared by the download steps.

Python ships its own certificate list, which does not include the root
certificates that corporate / university networks install for HTTPS
inspection (Netskope, Zscaler, ...). On such networks every download fails
with CERTIFICATE_VERIFY_FAILED even though browsers work. To avoid that, use
the operating system's trust store (macOS Keychain, Windows store, Linux CA
bundle) via `truststore`, which is what the browser trusts too.

Override: set SSL_CERT_FILE to a CA bundle and it is used instead.
"""
import os
import sys

if not os.environ.get("SSL_CERT_FILE"):
    try:
        import truststore
        truststore.inject_into_ssl()
    except ImportError:  # still works on ordinary networks
        pass

HINT = """
HTTPS certificate verification failed. This usually means the network
inspects HTTPS traffic (corporate/university firewall) and Python does not
trust the firewall's certificate.

Fix (either):
  * make sure the 'truststore' package is installed in this environment
    (conda env update -f environment.yml, or: pip install truststore), so
    Python uses the same certificates as your browser;
  * or point Python at a CA bundle that includes the firewall's root
    certificate:  export SSL_CERT_FILE=/path/to/bundle.pem
"""


def stop_if_certificate_error(exc):
    """Retrying cannot fix a certificate problem: stop with instructions."""
    if "CERTIFICATE_VERIFY_FAILED" in str(exc):
        sys.exit(f"{exc}\n{HINT}")
