package ru.biosoft.mutationeffect.data.coord_mapping;

//Given a mapping from S to S' return mapping from S' to S
public class InverseMapping extends CoordinateMappingArray
{
    public InverseMapping(CoordinateMapping source)
    {
        super( source.getOutputBounds(), source.getInputBounds() );
        for( int pos = source.getInputBounds().from; pos <= source.getInputBounds().to; pos++ )
        {
            int mapped = source.get( pos );
            if( mapped != -1 )
            {
            	if(source.get(mapped) != -1)
            		throw new IllegalStateException("Ambiguous mapping");
                set( mapped, pos );
            }
        }
    }
}