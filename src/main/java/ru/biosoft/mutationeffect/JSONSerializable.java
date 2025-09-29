package ru.biosoft.mutationeffect;

import javax.json.JsonValue;

public interface JSONSerializable {

	JsonValue toJSON();
	void fromJSON(JsonValue jsonO);
}
