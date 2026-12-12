"""Regression checks for the dashboard's upload and session boundary."""

import base64
import unittest

from spatial_tools.dashboard.app import create_app


class DashboardUploadTests(unittest.TestCase):
    def setUp(self):
        self.app = create_app()
        self.first = self.app.server.test_client()
        self.second = self.app.server.test_client()
        for client in (self.first, self.second):
            self.assertEqual(client.get("/").status_code, 200)

    def invoke(self, client, output_id, inputs, state=None):
        key, callback = next(
            (key, callback)
            for key, callback in self.app.callback_map.items()
            if isinstance(callback["output"], list)
            and any(output.component_id == output_id for output in callback["output"])
        )
        response = client.post("/_dash-update-component", json={
            "output": key,
            "outputs": [
                {"id": output.component_id, "property": output.component_property}
                for output in callback["output"]
            ],
            "inputs": inputs,
            "state": state or [],
            "changedPropIds": [f"{item['id']}.{item['property']}" for item in inputs],
        })
        self.assertEqual(response.status_code, 200, response.get_data(as_text=True))
        return response.get_json()["response"]

    def upload(self, client, component, output, filename, data):
        content = "data:application/octet-stream;base64," + base64.b64encode(data).decode()
        return self.invoke(
            client, output, [{"id": component, "property": "contents", "value": content}],
            [{"id": component, "property": "filename", "value": filename}],
        )

    def dataset_options(self, client):
        result = self.invoke(client, "selected_adata", [{"id": "annotations_revision", "property": "data", "value": None}])
        return result["selected_adata"]["options"]

    def test_uploaded_annotations_are_visible_only_to_the_uploading_session(self):
        result = self.upload(self.first, "upload_adata", "annotations_revision", "spots.csv", b"barcode,cell_type\nL7_1,A\n")
        revision = result["annotations_revision"]["data"]
        self.assertTrue(revision)
        self.assertEqual(self.dataset_options(self.first), ["spots.csv"])
        self.assertEqual(self.dataset_options(self.second), [])
        replacement = self.upload(
            self.first, "upload_adata", "annotations_revision", "spots.csv", b"barcode,cell_type\nL7_1,B\n"
        )
        self.assertNotEqual(replacement["annotations_revision"]["data"], revision)

    def test_browser_upload_requires_a_spatial_bundle(self):
        with self.assertLogs("spatial_tools.dashboard.callbacks", level="ERROR"):
            result = self.upload(self.first, "upload_spatial_tools", "spatial_revision", "old.len", b"sample")
        self.assertEqual(result["spatial_upload_status"]["children"], "Upload a SpatialTools .npz bundle")
        self.assertNotIn("spatial_revision", result)

    def test_callback_component_ids_exist_in_layout(self):
        layout = self.first.get("/_dash-layout").get_json()
        ids = set()
        pending = [layout]
        while pending:
            item = pending.pop()
            if isinstance(item, dict):
                props = item.get("props")
                if isinstance(props, dict) and "id" in props:
                    ids.add(props["id"])
                pending.extend(item.values())
            elif isinstance(item, list):
                pending.extend(item)

        for callback in self.app.callback_map.values():
            outputs = callback["output"]
            if not isinstance(outputs, list):
                outputs = [outputs]
            referenced = {entry["id"] for entry in callback["inputs"] + callback["state"]}
            referenced.update(output.component_id for output in outputs)
            self.assertEqual(referenced - ids, set())
